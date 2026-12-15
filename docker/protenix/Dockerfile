FROM vemlp-cn-beijing.cr.volces.com/preset-images/pytorch:2.7.1-cu12.6.3-py3.11-ubuntu22.04

# Set environment variables
ENV DEBIAN_FRONTEND=noninteractive \
    TZ=Asia/Shanghai \
    PYTHONDONTWRITEBYTECODE=1 \
    PYTHONUNBUFFERED=1 \
    CUTLASS_PATH=/opt/cutlass

# Install system dependencies
RUN apt-get update && \
    apt-get install -y --no-install-recommends \
    git \
    g++ \
    gcc \
    libc6-dev \
    make \
    postgresql \
    hmmer \
    kalign \
    && apt-get clean \
    && rm -rf /var/lib/apt/lists/*

# Set working directory
WORKDIR /app

# Clone CUTLASS
RUN git clone -b v3.5.1 https://github.com/NVIDIA/cutlass.git /opt/cutlass

# Protenix is pinned to a fixed commit so that every build gets the same
# code. Change PROTENIX_COMMIT to move to a newer Protenix.
ARG PROTENIX_COMMIT=c3bfc365b3e1341a11935eddfe7bfdc308092147

# Clone Protenix and install it with "python3 -m pip", so the packages go
# into the same Python that python3 runs. click is installed explicitly:
# runner/batch_inference.py imports it, but Protenix's requirements.txt
# doesn't list it.
RUN git clone https://github.com/bytedance/Protenix.git /app \
    && git -C /app checkout ${PROTENIX_COMMIT} \
    && python3 -m pip install --no-cache-dir -r /app/requirements.txt click -i https://pypi.org/simple \
    && python3 -m pip install --no-cache-dir -e /app

# The pipeline calls "python"; make sure it exists and is the same
# interpreter as python3.
RUN if ! command -v python >/dev/null 2>&1; then \
        ln -s "$(command -v python3)" /usr/local/bin/python; \
    fi

# The base image installs its Python (miniconda, with PyTorch and
# everything pip adds above) under /root/miniconda3, and /root is readable
# only by root. Docker builds run as root, so everything works there, but
# Apptainer runs the image as the calling user, who can't enter /root:
# python3 then falls back to the system Python, without click or Protenix,
# and "python" (which points into /root) seems not to exist (#14).
# Let every user read and run that Python.
RUN chmod a+rx /root \
    && chmod -R a+rX /root/miniconda3 /app

# Fail the build, rather than a pipeline run, if Protenix can't be imported
# the way Apptainer runs the image: as an unprivileged user with a
# different home folder and no personal package folder (python -s).
RUN for py in python python3; do \
        runuser -u nobody -- env HOME=/tmp PATH="$PATH" "$py" -s -c \
            "import sys, click, ml_collections, Bio, protenix; print(sys.executable, 'protenix', protenix.__version__, 'click', click.__file__)" \
        || exit 1; \
    done \
    && [ "$(runuser -u nobody -- env PATH="$PATH" sh -c 'command -v python3')" = "$(command -v python3)" ]

# Set default entrypoint
ENTRYPOINT ["python", "/app/runner/inference.py"]
