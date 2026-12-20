import sys

if __name__ == "__main__":
    if len(sys.argv) > 1 and sys.argv[1] not in ("gui",):
        from .cli import main
        sys.exit(main())
    from .gui.app import main
    sys.exit(main())
