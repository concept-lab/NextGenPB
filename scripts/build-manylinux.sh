#!/usr/bin/env bash
set -euo pipefail

arch=$(uname -m)
case "$arch" in
    x86_64)
        platform=linux/amd64
        digest=277f0f39fe27975b3e40beaab66f459089f574bd0429b84baa319052a9fada8a
        gmpxx_sha=897098526c5267a92a4cacb9d89b3f89320e0f5449f02acfc17b0bbeb343df68
        gmp_sha=6db55f38b5233d298e2daa82399d07e4b924a99c82c3c6d85c8af018c9b9bf55
        mpfr_sha=c9bbfb0d63e7b02b92f2733b79089ae38131818be27d3c991943514ad4f8e9c1
        ;;
    aarch64|arm64)
        arch=aarch64
        platform=linux/arm64
        digest=26d6f1dc5123defd732bff3c3684b6b641176f73f1fedd14bf232193169de671
        gmpxx_sha=7d544529996efea6b7cc9a689a526050095ceffea4143ec5907191a549b58059
        gmp_sha=57de0212667c789e938c7c239f9d50e62922e503d6464929e935a60e48d11840
        mpfr_sha=68b0a26a5e62365ad86c312793a1b757633a9001bc58234307206f61ce1c93c1
        ;;
    *)
        echo "Unsupported build architecture: $arch" >&2
        exit 1
        ;;
esac
tag=manylinux_2_28_$arch
if [[ ${1:-} != --inside ]]; then
    cd "$(dirname "$0")/.."
    mkdir -p wheelhouse
    exec docker run --rm --platform "$platform" \
        -v "$PWD:/src:ro" -v "$PWD/wheelhouse:/out" -w /build \
        -e SOURCE_DATE_EPOCH="$(git log -1 --format=%ct)" \
        -e CMAKE_BUILD_PARALLEL_LEVEL="${CMAKE_BUILD_PARALLEL_LEVEL:-2}" \
        "quay.io/pypa/$tag@sha256:$digest" bash /src/scripts/build-manylinux.sh --inside
fi

export TMPDIR=$PWD PATH=/opt/python/cp312-cp312/bin:$PATH
fetch() {
    curl -fsSL --retry 3 -o "$1" "$2"
    echo "$3  $1" | sha256sum -c -
}

# Match the runtime libraries already present in the pinned AlmaLinux image.
repo=https://repo.almalinux.org/almalinux/8
fetch gmpxx.rpm "$repo/BaseOS/$arch/os/Packages/gmp-c++-6.1.2-11.el8.$arch.rpm" "$gmpxx_sha"
fetch gmp.rpm "$repo/BaseOS/$arch/os/Packages/gmp-devel-6.1.2-11.el8.$arch.rpm" "$gmp_sha"
fetch mpfr.rpm "$repo/AppStream/$arch/os/Packages/mpfr-devel-3.1.6-1.el8.$arch.rpm" "$mpfr_sha"
rpm -i gmpxx.rpm gmp.rpm mpfr.rpm

python -m pip install --no-cache-dir cmake==3.31.6 ninja==1.11.1.4 \
    scikit-build-core==0.11.6 packaging==25.0 pathspec==0.12.1

fetch boost.tar.bz2 https://archives.boost.io/release/1.83.0/source/boost_1_83_0.tar.bz2 \
    6478edfe2f3305127cffe8caf73ea0176c53769f4bf1585be237eb30798c3b8e
tar xf boost.tar.bz2
(
    cd boost_1_83_0
    ./bootstrap.sh --with-libraries=filesystem,thread,system
    ./b2 -d0 -j"$CMAKE_BUILD_PARALLEL_LEVEL" variant=release link=shared install
)
fetch tbb.tar.gz https://codeload.github.com/oneapi-src/oneTBB/tar.gz/refs/tags/v2021.11.0 \
    782ce0cab62df9ea125cdea253a50534862b563f1d85d4cda7ad4e77550ac363
tar xf tbb.tar.gz
cmake -S oneTBB-2021.11.0 -B tbb -G Ninja -DCMAKE_BUILD_TYPE=Release \
    -DTBB_TEST=OFF -DTBB_STRICT=OFF -DTBB_EXAMPLES=OFF
cmake --build tbb --target install
ldconfig /usr/local/lib64 /usr/local/lib

fetch cgal.tar.xz https://github.com/CGAL/cgal/releases/download/v5.6.1/CGAL-5.6.1.tar.xz \
    cdb15e7ee31e0663589d3107a79988a37b7b1719df3d24f2058545d1bcdd5837
tar xf cgal.tar.xz
mkdir -p notices/{boost,cgal,tbb}
cp boost_1_83_0/LICENSE_1_0.txt notices/boost/
cp oneTBB-2021.11.0/LICENSE.txt notices/tbb/
cp CGAL-5.6.1/LICENSE{,.GPL,.LGPL,.BSL} notices/cgal/
cp -r /usr/share/licenses/{gcc,gmp,mpfr} notices/
export CMAKE_ARGS="-DCGAL_DIR=$PWD/CGAL-5.6.1 -DNGPB_WHEEL_NOTICES=$PWD/notices"
python -m pip wheel --no-build-isolation --no-deps -w raw /src
auditwheel show raw/*.whl
auditwheel repair --plat "$tag" -w repaired raw/*.whl
auditwheel show repaired/*.whl
cp repaired/nextgenpb_lite-*-py3-none-*"$tag"*.whl /out/
