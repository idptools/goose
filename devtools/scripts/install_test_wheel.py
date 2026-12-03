"""Install the wheel just built by CI, including GOOSE's test dependencies."""

from pathlib import Path
import subprocess
import sys


if __name__ == '__main__':
    wheel, = Path('dist').glob('goose-*.whl')
    subprocess.run([sys.executable, '-m', 'pip', 'install', f'{wheel}[test]'], check=True)
