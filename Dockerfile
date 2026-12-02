# Linux x86_64 dependency build.
FROM ubuntu@sha256:186072bba1b2f436cbb91ef2567abca677337cfc786c86e107d25b7072feef0c
ARG PIXI_VERSION=0.70.2
ARG HARNESS_JOBS=4
ENV DEBIAN_FRONTEND=noninteractive TMPDIR=/opt/happy-tmp
RUN mkdir -p /opt/happy-tmp && \
    apt-get -o APT::Update::Error-Mode=any update && \
    apt-get install -y --no-install-recommends \
      ca-certificates curl bzip2 xz-utils tar bash coreutils \
      build-essential binutils ripgrep git patch && \
    rm -rf /var/lib/apt/lists/*
RUN mkdir -p /opt/pixi-download && \
    curl -fL --retry 3 \
      "https://github.com/prefix-dev/pixi/releases/download/v${PIXI_VERSION}/pixi-x86_64-unknown-linux-musl.tar.gz" \
      -o /opt/pixi-download/pixi.tar.gz && \
    tar -xzf /opt/pixi-download/pixi.tar.gz -C /usr/local/bin pixi && \
    rm -rf /opt/pixi-download && pixi --version
WORKDIR /opt/bootstrap-source
COPY pixi.toml pixi.lock ./
COPY external/ external/
RUN bash external/make_dependencies.sh
RUN PYTHON_BOOTSTRAP=/opt/bootstrap-source/.pixi/envs/default/bin/python \
      HARNESS_JOBS="$HARNESS_JOBS" bash external/bootstrap.sh /opt/bootstrap && \
    run=$(ls -d /opt/bootstrap/run-*) && \
    test "$(printf '%s\n' "$run" | wc -l)" -eq 1 && \
    chmod 0755 "$run" && \
    ln -s /opt/bootstrap-source/.pixi/envs/default /opt/happy-deps && \
    ln -s /opt/bootstrap-source/external/toolchain/.pixi/envs/default /opt/happy-toolchain && \
    ln -s "$run/python" /opt/python && ln -s "$run/openssl" /opt/openssl && \
    ln -s "$run/rtg6/rtg-build/install" /opt/rtg && \
    jdk=$(ls -d "$run"/source-bundle/sources/jdk/*) && ln -s "$jdk" /opt/jdk
ENV JAVA_HOME=/opt/jdk CMAKE_GENERATOR=Ninja
ENV PATH=/opt/happy-deps/bin:/opt/python/bin:$PATH
RUN /opt/python/bin/python3.14 -I -c 'import ssl,numpy,pandas,pysam; print(ssl.OPENSSL_VERSION)' && \
    /opt/rtg/rtg version
WORKDIR /opt

ARG HAPPY_VERSION=v0.3.16-beta
ARG SOURCE_REVISION=uncommitted
LABEL org.opencontainers.image.title="hap.py" \
      org.opencontainers.image.source="https://github.com/YuanfengZhang/hap.py" \
      org.opencontainers.image.version="${HAPPY_VERSION}" \
      org.opencontainers.image.revision="${SOURCE_REVISION}"
ENV JAVA_HOME=/opt/jdk TMPDIR=/opt/happy-tmp
ENV PATH=/opt/happy/bin:/opt/happy-deps/bin:/opt/python/bin:$PATH
WORKDIR /opt/happy-source
COPY . .
COPY external/rtg-licenses/ /opt/rtg/licenses/
RUN mkdir -p /data /opt/happy-tmp && chmod 1777 /data /opt/happy-tmp && \
    for module in /opt/python/lib/python3.14/lib-dynload/_ssl*.so /opt/python/lib/python3.14/lib-dynload/_hashlib*.so; do \
      /opt/happy-toolchain/bin/patchelf --set-rpath /opt/openssl/lib:/opt/happy-deps/lib "$module"; \
    done && \
    /opt/python/bin/python3.14 -I -c 'import ssl,hashlib; print(ssl.OPENSSL_VERSION)' && \
    /opt/python/bin/python3.14 -I install.py /opt/happy \
      --python-interpreter /opt/python/bin/python3.14 \
      --dependency-prefix /opt/happy-deps --toolchain-prefix /opt/happy-toolchain \
      --rtg-root /opt/rtg --with-rtgtools --scratch-path /opt/happy-build \
      --version "$HAPPY_VERSION" --no-tests && \
    mkdir -p /opt/happy-build/test-tmp && \
    bin_dir=/opt/happy/bin && TMPDIR=/opt/happy-build/test-tmp "$bin_dir/test_haplotypes" && \
    "$bin_dir/bcftools" --version && "$bin_dir/hap.py" --version && \
    /opt/happy/libexec/rtg-tools-install/rtg version && \
    rm -rf /opt/happy-build
WORKDIR /data
CMD ["/opt/happy/bin/hap.py", "--help"]
