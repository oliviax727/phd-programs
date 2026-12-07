import os
from pathlib import Path
import pty
import shutil
import subprocess
import tempfile
import unittest


SCRIPT = Path(__file__).resolve().parents[1] / "scripts" / "venv-install-script.sh"

FAKE_PYTHON = """\
#!/bin/bash
if [[ "$1" == "-c" && "$2" == *"sys._base_executable"* ]]; then
    echo "$0"
elif [[ "$1" == "-c" ]]; then
    [[ "${FAKE_SUPPORTED:-0}" == 1 || ( "${FAKE_NAMED:-0}" == 1 && "$0" == */python3.11 ) ]]
elif [[ "$1" == "--version" ]]; then
    echo "Python 3.11.0"
elif [[ "$1" == "-m" && "$2" == "venv" ]]; then
    echo venv >> "$FAKE_LOG"
    mkdir -p "$4/bin"
    cp "$0" "$4/bin/python"
    echo 'export FAKE_ACTIVATED=1' > "$4/bin/activate"
elif [[ "$1" == "-m" ]]; then
    echo "${*:2}" >> "$FAKE_LOG"
    if [[ "$2" == "pip" && "$3" == "install" && "${4:-}" == "-r" && "${FAKE_PIP_FAIL:-0}" == 1 ]]; then
        exit 1
    fi
fi
"""


class InstallerTests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.addCleanup(self.temp.cleanup)
        self.root = Path(self.temp.name)
        (self.root / "scripts").mkdir()
        self.script = self.root / "scripts" / SCRIPT.name
        shutil.copy(SCRIPT, self.script)
        (self.root / "requirements").mkdir()
        for profile in ("basic", "21cmfast", "oskarpy"):
            (self.root / "requirements" / f"requirements-{profile}.txt").write_text("")
        self.bin = self.root / "bin"
        self.bin.mkdir()
        for name in ("python3", "python3.11", "python3.12"):
            executable = self.bin / name
            executable.write_text(FAKE_PYTHON)
            executable.chmod(0o755)
        self.log = self.root / "commands.log"
        self.env = os.environ.copy()
        self.env.pop("BASH_ENV", None)
        self.env.pop("BASH_FUNC_module%%", None)
        self.env.update(PATH=f"{self.bin}:/usr/bin:/bin", FAKE_LOG=str(self.log))

    def run_installer(self, *args):
        return subprocess.run(
            ["bash", str(self.script), *args], env=self.env, capture_output=True, text=True
        )

    def test_selects_versioned_python_when_default_is_unsupported(self):
        self.env["FAKE_NAMED"] = "1"
        result = self.run_installer()
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertIn("python3.11", result.stdout)
        self.assertIn("ipykernel install", self.log.read_text())
        self.assertIn("requirements-basic.txt", self.log.read_text())

    def test_tries_modules_when_no_python_is_available(self):
        bash_env = self.root / "bash_env"
        bash_env.write_text(
            'module() { [[ "$1" == load && "$2" == python/3.11 ]] || return 1; '
            'export FAKE_SUPPORTED=1; }\n'
        )
        self.env["BASH_ENV"] = str(bash_env)
        result = self.run_installer()
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertIn("Using module python/3.11", result.stdout)

    def test_missing_python_does_not_clear_existing_environment(self):
        sentinel = self.root / ".venv" / "keep"
        sentinel.parent.mkdir()
        sentinel.write_text("keep")
        result = self.run_installer()
        self.assertNotEqual(result.returncode, 0)
        self.assertIn("Python 3.11 or 3.12", result.stderr)
        self.assertEqual(sentinel.read_text(), "keep")
        self.assertFalse(self.log.exists())

    def test_install_failure_stops_before_kernel_registration(self):
        self.env.update(FAKE_SUPPORTED="1", FAKE_PIP_FAIL="1")
        result = self.run_installer()
        self.assertNotEqual(result.returncode, 0)
        self.assertIn("pip install -r", self.log.read_text())
        self.assertNotIn("ipykernel", self.log.read_text())

    def test_selects_each_profile_by_argument(self):
        self.env["FAKE_SUPPORTED"] = "1"
        for choice, profile in (("1", "basic"), ("2", "21cmfast"), ("3", "oskarpy")):
            with self.subTest(choice=choice):
                result = self.run_installer(choice)
                self.assertEqual(result.returncode, 0, result.stderr)
                self.assertIn(f"requirements-{profile}.txt", self.log.read_text().splitlines()[-3])

    def test_oskar_build_uses_installed_basic_numpy(self):
        self.env["FAKE_SUPPORTED"] = "1"
        result = self.run_installer("3")
        self.assertEqual(result.returncode, 0, result.stderr)
        lines = self.log.read_text().splitlines()
        basic = next(i for i, line in enumerate(lines) if "requirements-basic.txt" in line)
        oskar = next(i for i, line in enumerate(lines) if "requirements-oskarpy.txt" in line)
        self.assertLess(basic, oskar)
        self.assertIn("--no-build-isolation", lines[oskar])

    def test_interactive_prompt_selects_profile_and_defaults_to_basic(self):
        self.env["FAKE_SUPPORTED"] = "1"
        for answer, profile in (("2\n", "21cmfast"), ("\n", "basic")):
            with self.subTest(answer=answer):
                master, slave = pty.openpty()
                try:
                    process = subprocess.Popen(
                        ["bash", str(self.script)], env=self.env, stdin=slave,
                        stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True,
                    )
                    os.close(slave)
                    slave = -1
                    os.write(master, answer.encode())
                    stdout, stderr = process.communicate(timeout=10)
                finally:
                    os.close(master)
                    if slave != -1:
                        os.close(slave)
                self.assertEqual(process.returncode, 0, stderr)
                self.assertIn("Select environment:", stdout)
                self.assertIn(f"requirements-{profile}.txt", self.log.read_text().splitlines()[-3])

    def test_invalid_selection_does_not_clear_existing_environment(self):
        sentinel = self.root / ".venv" / "keep"
        sentinel.parent.mkdir()
        sentinel.write_text("keep")
        for args in (("4",), ("",), ("1", "2")):
            with self.subTest(args=args):
                result = self.run_installer(*args)
                self.assertNotEqual(result.returncode, 0)
                self.assertEqual(sentinel.read_text(), "keep")
                self.assertFalse(self.log.exists())

    def test_sourcing_activates_environment_in_calling_shell(self):
        self.env["FAKE_SUPPORTED"] = "1"
        result = subprocess.run(
            ["bash", "-c", 'source "$1" 2; echo "activated=${FAKE_ACTIVATED:-0}"', "_", str(self.script)],
            env=self.env,
            capture_output=True,
            text=True,
        )
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertIn("activated=1", result.stdout)
        self.assertIn("requirements-21cmfast.txt", self.log.read_text())


if __name__ == "__main__":
    unittest.main()
