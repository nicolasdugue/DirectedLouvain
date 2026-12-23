# DEPRECATED: thin wrapper around CMake, kept for one release (roadmap issue 03).
# Prefer:
#     cmake -B build && cmake --build build -j
#
# `make` still produces bin/community and bin/hierarchy, as before.
# Extra CMake options can be passed with CMAKE_ARGS, e.g.
#     make CMAKE_ARGS="-DDL_SANITIZE=ON -DCMAKE_BUILD_TYPE=RelWithDebInfo"

BUILD_DIR ?= build
BUILD_TYPE ?= Release
CMAKE_ARGS ?=

.PHONY: all community hierarchy clean Debug

# Build type and sanitizers are always passed: CMake caches them, so a plain `make` after
# `make Debug` or `make CMAKE_ARGS=-DDL_SANITIZE=ON` would otherwise keep them. CMAKE_ARGS
# comes last and wins.
all:
	@echo "note: the Makefile is deprecated, use: cmake -B $(BUILD_DIR) && cmake --build $(BUILD_DIR)" >&2
	cmake -S . -B $(BUILD_DIR) -DCMAKE_BUILD_TYPE=$(BUILD_TYPE) -DDL_SANITIZE=OFF $(CMAKE_ARGS)
	cmake --build $(BUILD_DIR) -j
	mkdir -p bin
	cp $(BUILD_DIR)/bin/community $(BUILD_DIR)/bin/hierarchy bin/

community hierarchy: all

Debug:
	$(MAKE) all BUILD_TYPE=Debug

clean:
	rm -rf $(BUILD_DIR) bin obj
