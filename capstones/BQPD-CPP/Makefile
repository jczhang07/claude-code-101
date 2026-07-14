# BQPD-CPP top-level convenience wrapper around CMake.
# See NOTICE for licensing (AI-assisted port of R. Fletcher's BQPD).

BUILD       := cpp/build
DEBUG_BUILD := cpp/build-debug

.PHONY: all configure build test debug debug-test golden golden-sparse clean

all: build

# ---- Release build (optimized, default) ------------------------------------
configure:
	cmake -S cpp -B $(BUILD) -DCMAKE_BUILD_TYPE=Release

build: configure
	cmake --build $(BUILD) -j

test: build
	cd $(BUILD) && ctest --output-on-failure

# ---- Debug build (-g -O0, asserts + 1-based View bounds checking) -----------
# Uses a separate dir so it never clobbers the release build.
debug:
	cmake -S cpp -B $(DEBUG_BUILD) -DCMAKE_BUILD_TYPE=Debug -DBQPD_BOUNDS=ON
	cmake --build $(DEBUG_BUILD) -j

debug-test: debug
	cd $(DEBUG_BUILD) && ctest --output-on-failure

# ---- Fortran golden references ---------------------------------------------
golden:
	$(MAKE) -C reference golden

golden-sparse:
	$(MAKE) -C reference golden-sparse

clean:
	rm -rf $(BUILD) $(DEBUG_BUILD)
	$(MAKE) -C reference clean
