"""Module entry point for ``python -m orca_cluster_kit``."""

import sys

from .cli import main

if __name__ == "__main__":
    sys.exit(main())
