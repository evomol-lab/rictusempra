#!/usr/bin/env bash
# Linux launcher for Rictusempra 2.
#   ./rictusempra.sh                      -> GUI
#   ./rictusempra.sh predict "NCC(=O)O" --ph 7.4 --xtb   -> CLI
DIR="$(cd "$(dirname "$(readlink -f "$0")")" && pwd)"
cd "$DIR"
# The desktop session exports QT_XCB_GL_INTEGRATION=none, which disables
# OpenGL in Qt and leaves the window black. Let Qt pick GLX/EGL itself.
unset QT_XCB_GL_INTEGRATION
exec "$DIR/.venv/bin/python" -W ignore::SyntaxWarning -m rictusempra "$@"
