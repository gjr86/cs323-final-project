CXX      ?= g++
CXXFLAGS ?= -std=c++17 -O2 -Wall
TARGET   := schrodinger1D

# Folders to search for Eigen (each must contain Eigen/Dense)
EIGEN_CANDIDATES := /usr/include/eigen3 \
                    /usr/local/include/eigen3 \
                    /opt/homebrew/include/eigen3 \
                    /opt/local/include/eigen3 \
                    $(HOME)/eigen-3.4.0 \
                    ./eigen-3.4.0

# Override with: make EIGEN=/path/to/eigen
EIGEN ?= $(patsubst %/Eigen/Dense,%,$(firstword \
           $(wildcard $(addsuffix /Eigen/Dense,$(EIGEN_CANDIDATES)))))

.PHONY: run clean

$(TARGET): schrodinger1D.cpp
	@test -n "$(EIGEN)" || { \
	  echo "Eigen not found. Install it (apt install libeigen3-dev, brew install eigen)"; \
	  echo "or run: make EIGEN=/path/to/eigen   (folder containing Eigen/Dense)"; \
	  exit 1; }
	$(CXX) $(CXXFLAGS) -isystem $(EIGEN) -o $(TARGET) schrodinger1D.cpp

run: $(TARGET)
	./$(TARGET)

clean:
	rm -f $(TARGET) output.txt
	rm -f $(TARGET) output_rqi.txt