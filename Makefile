CXX      := g++
CXXFLAGS := -O2 -std=c++17
TARGETS  := debug debug2 validate make_cf

.PHONY: all clean

all: $(TARGETS)

%: %.cpp FemtoModels.hpp
	$(CXX) $(CXXFLAGS) $< -o $@

clean:
	rm -f $(TARGETS)
