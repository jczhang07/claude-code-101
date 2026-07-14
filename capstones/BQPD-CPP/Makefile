# BQPD-CPP top-level convenience wrapper around CMake.
# See NOTICE for licensing (AI-assisted port of R. Fletcher's BQPD).

BUILD := cpp/build

.PHONY: all configure build test golden clean

all: build

configure:
	cmake -S cpp -B $(BUILD) -DCMAKE_BUILD_TYPE=Release

build: configure
	cmake --build $(BUILD) -j

test: build
	cd $(BUILD) && ctest --output-on-failure

# Regenerate the Fortran golden reference for avgas.d.
golden:
	$(MAKE) -C reference golden

clean:
	rm -rf $(BUILD)
	$(MAKE) -C reference clean
