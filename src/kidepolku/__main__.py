"""Allow python -m kidepolku, also where the kidepolku command is not on PATH."""

import sys

from .cli import main

if __name__ == "__main__":
    sys.exit(main())
