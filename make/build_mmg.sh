#!/bin/sh
# Build MMG in mmg/build for `make prepare`, from the root of DES.
#
# env: MMG_LIB            the archive that DES links
#      MMG_CC, MMG_CXX    the compilers
#      MAKE               the make that runs this
build=mmg/build

# A build configured at another path (a mounted or copied tree) holds another host's objects:
# remove it. -ef compares directories, not strings, so a path reached through a symlink (macOS
# /tmp) still matches.
drop_foreign_build() {
    [ -f $build/CMakeCache.txt ] || return
    cached=$(sed -n 's/^CMAKE_CACHEFILE_DIR:INTERNAL=//p' $build/CMakeCache.txt)
    if [ ! "$cached" -ef $build ]; then
        echo "   MMG was configured in $cached, not here; rebuilding it..."
        rm -rf $build
    fi
}

# MMG is C, so CFLAGS is what reaches its objects, and cmake caches CMAKE_C_FLAGS from the
# environment on the first configure: an exported one would be baked in. A CMakeCache.txt without
# a Makefile is another generator's (CMAKE_GENERATOR) or a failed configure's, and cmake will not
# change a cached generator: it goes. SCOTCH, Elas and VTK are optional and stay off: cmake would
# take whichever the environment offers (the gospl env's VTK stops the configure), and DES links
# none of them.
configure() {
    command -v cmake >/dev/null || {
        echo "Missing: cmake, which configures the mmg submodule."
        echo "         Install: brew install cmake (macOS), apt install cmake (Debian/Ubuntu)"
        exit 1
    }
    echo "   Configuring MMG..."
    (cd $build && rm -f CMakeCache.txt && CFLAGS="" CXXFLAGS="" LDFLAGS="" \
        cmake -G "Unix Makefiles" -DCMAKE_C_COMPILER="$MMG_CC" -DCMAKE_CXX_COMPILER="$MMG_CXX" \
              -DUSE_SCOTCH=OFF -DUSE_ELAS=OFF -DUSE_VTK=OFF ..) || exit 1
}

# Only the two archives DES links, together, so that one stamp names both. The stamp is the
# revision in the archives, written only here: they are reused while the checkout drifts, and
# archives without a stamp claim no revision.
compile() {
    rm -f $build/.mmg-rev
    $MAKE -C $build libmmg2d_a libmmg3d_a || exit 1
    git -C mmg describe --always --dirty > $build/.mmg-rev 2>/dev/null || rm -f $build/.mmg-rev
}

drop_foreign_build
mkdir -p $build
[ -f "$MMG_LIB" ] || [ -f $build/Makefile ] || configure
[ -f "$MMG_LIB" ] || compile
