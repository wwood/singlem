import os
import subprocess
import sys
import unittest

path_to_script_dir = os.path.join(os.path.dirname(os.path.realpath(__file__)), '..')

CODE = "from singlem.hash_seed import ensure_fixed_hash_seed; ensure_fixed_hash_seed(); " \
    "import os; print(os.environ['PYTHONHASHSEED'], hash('abc'))"


class HashSeedTests(unittest.TestCase):
    def _run(self, seed):
        env = dict(os.environ)
        env.pop('PYTHONHASHSEED', None)
        if seed is not None:
            env['PYTHONHASHSEED'] = seed
        env['PYTHONPATH'] = path_to_script_dir + os.pathsep + env.get('PYTHONPATH', '')
        return subprocess.check_output([sys.executable, '-c', CODE], env=env).decode().split()

    def test_seed_is_fixed_when_unset(self):
        first = self._run(None)
        self.assertEqual('0', first[0])
        self.assertEqual(first, self._run(None))

    def test_seed_set_by_user_is_kept(self):
        self.assertEqual('5', self._run('5')[0])


if __name__ == '__main__':
    unittest.main()
