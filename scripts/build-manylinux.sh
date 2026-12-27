#!/usr/bin/env bash
set -euo pipefail

image=quay.io/pypa/manylinux_2_28_x86_64@sha256:277f0f39fe27975b3e40beaab66f459089f574bd0429b84baa319052a9fada8a
if [[ ${1:-} != --inside ]]; then
    cd "$(dirname "$0")/.."
    mkdir -p wheelhouse
    exec docker run --rm --platform linux/amd64 \
        -v "$PWD:/src:ro" -v "$PWD/wheelhouse:/out" -w /build \
        -e SOURCE_DATE_EPOCH="$(git log -1 --format=%ct)" \
        -e CMAKE_BUILD_PARALLEL_LEVEL="${CMAKE_BUILD_PARALLEL_LEVEL:-2}" \
        "$image" bash /src/scripts/build-manylinux.sh --inside
fi

export TMPDIR=$PWD PATH=/opt/python/cp312-cp312/bin:$PATH
fetch() {
    curl -fsSL --retry 3 -o "$1" "$2"
    echo "$3  $1" | sha256sum -c -
}

# Match the runtime libraries already present in the pinned AlmaLinux image.
repo=https://repo.almalinux.org/almalinux/8
fetch gmpxx.rpm "$repo/BaseOS/x86_64/os/Packages/gmp-c++-6.1.2-11.el8.x86_64.rpm" \
    897098526c5267a92a4cacb9d89b3f89320e0f5449f02acfc17b0bbeb343df68
fetch gmp.rpm "$repo/BaseOS/x86_64/os/Packages/gmp-devel-6.1.2-11.el8.x86_64.rpm" \
    6db55f38b5233d298e2daa82399d07e4b924a99c82c3c6d85c8af018c9b9bf55
fetch mpfr.rpm "$repo/AppStream/x86_64/os/Packages/mpfr-devel-3.1.6-1.el8.x86_64.rpm" \
    c9bbfb0d63e7b02b92f2733b79089ae38131818be27d3c991943514ad4f8e9c1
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
auditwheel repair --plat manylinux_2_28_x86_64 -w repaired raw/*.whl
auditwheel show repaired/*.whl
cp repaired/nextgenpb_lite-*-py3-none-*manylinux_2_28_x86_64*.whl /out/
