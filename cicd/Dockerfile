FROM anaconda/miniconda:26.9.4

# Make the base environment available to noninteractive commands.
ENV PATH="/opt/miniconda3/bin:${PATH}"

WORKDIR /

# Install dependencies separately so code changes can reuse this layer.
COPY cicd/environment.yml /tmp/environment.yml

RUN conda tos accept --override-channels \
        --channel https://repo.anaconda.com/pkgs/main \
    && conda tos accept --override-channels \
        --channel https://repo.anaconda.com/pkgs/r \
    && conda env update \
        --file /tmp/environment.yml \
        --name base \
    && conda clean --all -y

# Include ci_build.sh and the actual code being tested.
COPY . /reCOGnizer

RUN bash /reCOGnizer/cicd/ci_build.sh \
    && command -v recognizer \
    && recognizer --version

CMD ["recognizer", "--help"]