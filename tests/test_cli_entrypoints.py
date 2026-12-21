"""Installed command-line entry points for fun-miREval."""

import unittest
from importlib.metadata import distribution


class ConsoleEntryPointTests(unittest.TestCase):
    def test_public_commands_are_registered(self):
        scripts = {
            entry.name: entry.value
            for entry in distribution("fun-mireval").entry_points
            if entry.group == "console_scripts"
        }
        expected = {
            "fun-mireval": "funmireval.benchmark:main",
            "fun-mireval-experiments": "funmireval.experiments_pipeline:main",
            "fun-mireval-add": "funmireval.add_experiment:main",
            "fun-mireval-download-data": "funmireval.published_data:main",
        }
        for name, target in expected.items():
            with self.subTest(command=name):
                self.assertEqual(scripts.get(name), target)


if __name__ == "__main__":
    unittest.main()
