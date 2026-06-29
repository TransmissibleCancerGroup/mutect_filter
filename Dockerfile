ARG TARGET_IMAGE_PLATFORM=linux/amd64

FROM --platform=${TARGET_IMAGE_PLATFORM} ubuntu:22.04 AS build

ENV DEBIAN_FRONTEND=noninteractive

RUN apt-get update && apt-get install -y \
    software-properties-common \
    && add-apt-repository ppa:ubuntu-toolchain-r/test \
    && apt-get update \
    && apt-get install -y \
        build-essential \
        cmake \
        git \
        autoconf \
        automake \
        libtool \
        pkg-config \
        zlib1g-dev \
        libbz2-dev \
        liblzma-dev \
        libdeflate-dev \
 && rm -rf /var/lib/apt/lists/*

WORKDIR /src
COPY . .

# Build
RUN cmake -S . -B mfbuild -DCMAKE_BUILD_TYPE=Release && cmake --build mfbuild
RUN cmake -S . -B mfdebug -DCMAKE_BUILD_TYPE=RelWithDebInfo && cmake --build mfdebug

RUN strip mfbuild/mutect_filter || true
RUN strip mfdebug/mutect_filter || true


# ---- export stage (clean artifact) ----
FROM --platform=${TARGET_IMAGE_PLATFORM} ubuntu:22.04 AS export

WORKDIR /out
COPY --from=build /src/mfbuild/mutect_filter /out/mutect_filter
COPY --from=build /src/mfdebug/mutect_filter /out/mutect_filter_debug

RUN chmod +x /out/mutect_filter /out/mutect_filter_debug

ENTRYPOINT ["/bin/bash"]