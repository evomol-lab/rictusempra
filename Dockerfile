# Rictusempra 2: web interface (Flask) + command line, with GFN2-xTB, PROPKA and PDB2PQR.
#
# Build from the repository root (the image needs rictusempra_app/ and the bundled pkasolver/).
# Image names are fully qualified so the same file builds with Docker and Podman.
#
#   podman build -t docker.io/evomol/rictusempra:2.0.0 .
#   podman run --rm -p 5070:5070 docker.io/evomol/rictusempra:2.0.0                    # web interface
#   podman run --rm -v "$PWD":/data -w /data docker.io/evomol/rictusempra:2.0.0 \
#       python -m rictusempra predict "NCC(=O)O" --ph 7.4 --sdf out.sdf             # command line

ARG PYTHON_IMAGE=docker.io/library/python:3.12-slim

# ---------------------------------------------------------------- build stage
FROM ${PYTHON_IMAGE} AS build
ENV PIP_NO_CACHE_DIR=1 PIP_DISABLE_PIP_VERSION_CHECK=1
RUN python -m venv /opt/venv
COPY rictusempra_app/requirements-web.txt /tmp/requirements-web.txt
RUN /opt/venv/bin/pip install -r /tmp/requirements-web.txt
# pkasolver (MIT) with its 25 trained models; the GitHub version no longer builds.
COPY pkasolver /tmp/pkasolver
RUN /opt/venv/bin/pip install --no-build-isolation --no-deps /tmp/pkasolver

# ---------------------------------------------------------------- runtime stage
FROM ${PYTHON_IMAGE}
LABEL org.opencontainers.image.title="Rictusempra" \
      org.opencontainers.image.description="Microspecies, coupled tautomerism/pKa and protonation states of small molecules, in water or in a protein pocket" \
      org.opencontainers.image.source="https://github.com/evomol-lab/rictusempra" \
      org.opencontainers.image.vendor="EvoMol-Lab, BioME, UFRN" \
      org.opencontainers.image.licenses="MIT"
# libxrender/libxext: needed by the RDKit wheels (2D drawing).
RUN apt-get update && apt-get install -y --no-install-recommends libxrender1 libxext6 \
    && rm -rf /var/lib/apt/lists/*
ENV PATH=/opt/venv/bin:$PATH \
    PYTHONUNBUFFERED=1 \
    PYTHONDONTWRITEBYTECODE=1 \
    PYTHONPATH=/opt/rictusempra \
    RICTUSEMPRA_HOST=0.0.0.0 \
    RICTUSEMPRA_PORT=5070 \
    RICTUSEMPRA_JOBS_DIR=/opt/rictusempra/rictusempra_jobs \
    RICTUSEMPRA_XTB=/opt/rictusempra/third_party/xtb-linux/xtb-dist/bin/xtb \
    XTBPATH=/opt/rictusempra/third_party/xtb-linux/xtb-dist/share/xtb \
    LOCALAPPDATA=/opt/rictusempra/rictusempra_jobs \
    OMP_STACKSIZE=1G
COPY --from=build /opt/venv /opt/venv
WORKDIR /opt/rictusempra
COPY rictusempra_app/RictusempraGUI.py rictusempra_app/DOCUMENTATION.md rictusempra_app/README.md ./
COPY rictusempra_app/rictusempra/ rictusempra/
COPY rictusempra_app/templates/ templates/
COPY rictusempra_app/static/ static/
# GFN2-xTB 6.7.1 (LGPL-3.0), static Linux build shipped with the desktop version: binary + parameters.
COPY rictusempra_app/third_party/xtb-linux/xtb-dist/bin/xtb third_party/xtb-linux/xtb-dist/bin/xtb
COPY rictusempra_app/third_party/xtb-linux/xtb-dist/share/ third_party/xtb-linux/xtb-dist/share/
COPY LICENSE ./
# Jobs of the web interface and the xTB energy cache (Rictusempra/xtb_cache.sqlite); mount a host
# directory here to keep them.
RUN mkdir -p rictusempra_jobs && chmod 777 rictusempra_jobs
EXPOSE 5070
# Python running as PID 1 ignores SIGTERM; SIGINT stops the Flask server cleanly.
STOPSIGNAL SIGINT
# Absolute path: Apptainer images built from this one (docker://...) ignore WORKDIR.
CMD ["python", "/opt/rictusempra/RictusempraGUI.py"]
