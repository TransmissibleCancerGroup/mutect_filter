ARG TARGET_IMAGE_PLATFORM=linux/amd64

FROM --platform=${TARGET_IMAGE_PLATFORM} alpine:3.21 AS build

RUN apk add --no-cache \
        build-base cmake git autoconf automake libtool pkgconf file \
        zlib-dev zlib-static \
        bzip2-dev bzip2-static \
        xz-dev xz-static \
        libdeflate-dev libdeflate-static

WORKDIR /src
COPY . .

RUN cmake -S . -B mfbuild -DCMAKE_BUILD_TYPE=Release        -DSTATIC_BUILD=ON && cmake --build mfbuild -j
RUN cmake -S . -B mfdebug -DCMAKE_BUILD_TYPE=RelWithDebInfo -DSTATIC_BUILD=ON && cmake --build mfdebug -j

# Strip only the release build; stripping RelWithDebInfo throws away the debug info
RUN strip mfbuild/mutect_filter

# Fail the build if anything ended up dynamically linked
RUN file mfbuild/mutect_filter mfdebug/mutect_filter \
 && file mfbuild/mutect_filter | grep -q 'static' \
 && file mfdebug/mutect_filter | grep -q 'static'


# ---- export stage: only the binaries ----
FROM scratch AS export
COPY --from=build /src/mfbuild/mutect_filter /mutect_filter
COPY --from=build /src/mfdebug/mutect_filter /mutect_filter_debug
