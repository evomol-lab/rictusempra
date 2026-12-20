"""Frozen-app entry point (PyInstaller): GUI without arguments, CLI otherwise."""
import multiprocessing
import sys

if __name__ == "__main__":
    multiprocessing.freeze_support()
    if len(sys.argv) > 1 and sys.argv[1] != "gui":
        from rictusempra.cli import main
        sys.exit(main())
    from rictusempra.gui.app import main
    sys.exit(main())
