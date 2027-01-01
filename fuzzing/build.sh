#!/bin/bash -eu

export DEPS_PATH=/src/deps
mkdir $DEPS_PATH

# Build libxml2 without ICU support, https://github.com/igraph/igraph/issues/1992
# Building libxml2 from scratch is also required for MemorySanitizer.
# It may be necessary to leave CMAKE_BUILD_TYPE empty and specify LIBXML2_WITH_MODULES=OFF
# in order for fuzz introspector builds to succeed (details unverified).
LIBXML2_VERSION=2.15.4
cd $SRC
wget https://download.gnome.org/sources/libxml2/${LIBXML2_VERSION%.*}/libxml2-$LIBXML2_VERSION.tar.xz
tar xf libxml2-$LIBXML2_VERSION.tar.xz
cd libxml2-$LIBXML2_VERSION
mkdir build && cd build
CFLAGS="$CFLAGS -O2" cmake .. -DCMAKE_INSTALL_PREFIX=$DEPS_PATH -DBUILD_SHARED_LIBS=OFF -DLIBXML2_WITH_ICU=OFF -DLIBXML2_WITH_PYTHON=OFF -DLIBXML2_WITH_TESTS=OFF -DLIBXML2_WITH_ZLIB=OFF -DLIBXML2_WITH_LZMA=OFF -DLIBXML2_WITH_PROGRAMS=OFF -DLIBXML2_WITH_MODULES=OFF
make install -j$(nproc)

# Build a recent flex. It is a build tool, so it is compiled without the
# fuzzing/sanitizer flags (and without -m32 on i386).
FLEX_VERSION=2.7.26
cd $SRC
wget https://github.com/westes/flex/releases/download/v$FLEX_VERSION/flex-$FLEX_VERSION.tar.gz
tar xf flex-$FLEX_VERSION.tar.gz
cd flex-$FLEX_VERSION
env -u CFLAGS -u CXXFLAGS -u LDFLAGS ./configure --disable-nls
env -u CFLAGS -u CXXFLAGS -u LDFLAGS make -j$(nproc)
FLEX_EXECUTABLE=$SRC/flex-$FLEX_VERSION/src/flex

# Build igraph
cd $SRC/igraph
mkdir build && cd build
# CMAKE_BUILD_TYPE=None is an arbitrary value that prevents the automatic Release
# build type setting, allowing OSS-Fuzz to pass on its own optimization flags.
cmake .. -DIGRAPH_WARNINGS_AS_ERRORS=OFF -DCMAKE_BUILD_TYPE=None -DCMAKE_PREFIX_PATH=$DEPS_PATH -DFLEX_KEEP_LINE_NUMBERS=ON -DFLEX_EXECUTABLE=$FLEX_EXECUTABLE
make -j$(nproc)


# Create seed corpus
zip $OUT/read_edgelist_seed_corpus.zip \
        $SRC/igraph/fuzzing/test_inputs/*.el

zip $OUT/read_dimacs_flow_seed_corpus.zip \
        $SRC/igraph/examples/simple/*.max \
        $SRC/igraph/tests/unit/*.max \
        $SRC/igraph/fuzzing/test_inputs/*.max

zip $OUT/read_dl_seed_corpus.zip \
        $SRC/igraph/examples/simple/*.dl \
        $SRC/igraph/tests/unit/*.dl

zip $OUT/read_gml_seed_corpus.zip \
        $SRC/igraph/examples/simple/*.gml \
        $SRC/igraph/tests/regression/*.gml \
        $SRC/igraph/tests/unit/*.gml \
        $SRC/igraph/fuzzing/test_inputs/*.gml

zip $OUT/read_graphdb_seed_corpus.zip \
        $SRC/igraph/fuzzing/test_inputs/*.A?? \
        $SRC/igraph/fuzzing/test_inputs/*.B?? \
        $SRC/igraph/examples/simple/*.A?? \
        $SRC/igraph/tests/unit/*.A??

zip $OUT/read_graphml_seed_corpus.zip \
        $SRC/igraph/examples/simple/*.graphml \
        $SRC/igraph/tests/unit/*.graphml \
        $SRC/igraph/tests/unit/graphml-*.xml \
        $SRC/igraph/tests/regression/*.graphml \
        $SRC/igraph/fuzzing/test_inputs/*.graphml

zip $OUT/read_lgl_seed_corpus.zip \
        $SRC/igraph/examples/simple/*.lgl

zip $OUT/read_ncol_seed_corpus.zip \
        $SRC/igraph/fuzzing/test_inputs/*.ncol

zip $OUT/read_pajek_seed_corpus.zip \
        $SRC/igraph/examples/simple/links.net \
        $SRC/igraph/tests/unit/*.net \
        $SRC/igraph/tests/regression/*.net

zip $OUT/write_all_gml_seed_corpus.zip \
        $SRC/igraph/examples/simple/*.gml \
        $SRC/igraph/tests/regression/*.gml \
        $SRC/igraph/tests/unit/*.gml \
        $SRC/igraph/fuzzing/test_inputs/*.gml

zip $OUT/write_all_graphml_seed_corpus.zip \
        $SRC/igraph/examples/simple/*.graphml \
        $SRC/igraph/tests/unit/*.graphml \
        $SRC/igraph/tests/unit/graphml-*.xml \
        $SRC/igraph/tests/regression/*.graphml \
        $SRC/igraph/fuzzing/test_inputs/*.graphml

cd $SRC/igraph

XML2_FLAGS=`$DEPS_PATH/bin/xml2-config --cflags --libs`

# disabled:
#  - nothing at the moment
TARGETS="read_edgelist read_dl read_gml read_graphdb read_graphml read_lgl read_ncol read_pajek read_dimacs_flow write_all_gml write_all_graphml bliss edge_connectivity vertex_connectivity vertex_separators basic_properties_directed basic_properties_undirected linear_algos_directed linear_algos_undirected centrality community weighted_centrality weighted_community misc_algos misc_algos_weighted spatial"

# The round-trip fuzzers parse GML and GraphML input, respectively.
cp ./fuzzing/read_gml.dict $OUT/write_all_gml.dict
cp ./fuzzing/read_graphml.dict $OUT/write_all_graphml.dict

for TARGET in $TARGETS
do
  if [ -e ./fuzzing/$TARGET.dict ]
  then
    cp ./fuzzing/$TARGET.dict $OUT
  fi
  $CXX $CXXFLAGS -I$SRC/igraph/build/include -I$SRC/igraph/include -o $TARGET.o -c ./fuzzing/$TARGET.cpp
  $CXX $CXXFLAGS $LIB_FUZZING_ENGINE $TARGET.o -o $OUT/$TARGET ./build/src/libigraph.a $XML2_FLAGS
done
