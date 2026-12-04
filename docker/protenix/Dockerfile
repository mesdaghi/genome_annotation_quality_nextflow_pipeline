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

# Fail the build, rather than a pipeline run, if the Python set-up is wrong
RUN python --version \
    && python -c "import sys; assert sys.executable and sys.version_info >= (3, 11), sys.version" \
    && python -c "import click, ml_collections, Bio, protenix; print('protenix', protenix.__version__)" \
    && [ "$(python -c 'import sys; print(sys.prefix)')" = "$(python3 -c 'import sys; print(sys.prefix)')" ]

# Set default entrypoint
ENTRYPOINT ["python", "/app/runner/inference.py"]
