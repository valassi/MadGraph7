# Copyright (C) 2026 CERN.
# Licensed under the GNU Lesser General Public License (version 3 or later).
# Created by A. Valassi (Dec 2026) for project MadVfold (arXiv:2609.23500).
# Build libvfold_pyamplicol.so (MadVfold mode VP) from the pyAmpliCol wheel of ../venv
Y    := $(abspath ..)
SDK  := $(Y)/venv/lib/python3.12/site-packages/pyamplicol/_sdk
CAPI := $(Y)/sdk/librusticol_capi.a
CXX  ?= g++
all: $(Y)/lib/libvfold_pyamplicol.so
$(CAPI): $(SDK)/lib/librusticol_capi.a.xz
	mkdir -p $(Y)/sdk && xz -dc $< > $@
$(Y)/lib/libvfold_pyamplicol.so: vfold_pyamplicol.cpp $(CAPI)
	mkdir -p $(Y)/lib
	$(CXX) -std=c++17 -O2 -fPIC -shared -I$(SDK)/include $< -o $@ \
	  -Wl,--exclude-libs,ALL $(CAPI) -lgcc_s -lutil -lrt -lpthread -lm -ldl
.PHONY: all tests clean
clean:
	rm -f $(Y)/lib/libvfold_pyamplicol.so $(Y)/test/testVfoldPyac $(Y)/test/benchVfoldPyac
# The standalone tests (test/testVfoldPyac: against MadLoop reference values; test/benchVfoldPyac: timing)
tests: $(Y)/test/testVfoldPyac $(Y)/test/benchVfoldPyac
$(Y)/test/%: $(Y)/test/%.cpp
	$(CXX) -std=c++17 -O2 $< -o $@ -ldl
