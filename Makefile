# Compiler
CXX = g++
CXXFLAGS = -Wall -O3 -fopenmp -I/opt/Anaconda/anaconda3/include

# Libraries
HDF5LIB = -L/opt/Anaconda/anaconda3/lib -Wl,-rpath,/opt/Anaconda/anaconda3/lib -lhdf5
BLASLIB = -lcblas -latlas

# Targets
TARGETS = proj2-forloops proj2-forloops-opt1 proj2-cblas-opt1 proj2-forloops-opt2 proj2-cblas-opt2

all: $(TARGETS)

# Minimum requirement version
proj2-forloops: proj2-forloops.cc
	$(CXX) $(CXXFLAGS) proj2-forloops.cc -o proj2-forloops $(HDF5LIB)

# Option 1 for-loop version
proj2-forloops-opt1: proj2-forloops-opt1.cc
	$(CXX) $(CXXFLAGS) proj2-forloops-opt1.cc -o proj2-forloops-opt1 $(HDF5LIB)

# Option 1 CBLAS version
proj2-cblas-opt1: proj2-cblas-opt1.cc
	$(CXX) $(CXXFLAGS) proj2-cblas-opt1.cc -o proj2-cblas-opt1 $(HDF5LIB) $(BLASLIB)

# Option 2 for-loop version
proj2-forloops-opt2: proj2-forloops-opt2.cc
	$(CXX) $(CXXFLAGS) proj2-forloops-opt2.cc -o proj2-forloops-opt2 $(HDF5LIB)

# Option 2 CBLAS version
proj2-cblas-opt2: proj2-cblas-opt2.cc
	$(CXX) $(CXXFLAGS) proj2-cblas-opt2.cc -o proj2-cblas-opt2 $(HDF5LIB) $(BLASLIB)

# clean
clean:
	rm -f $(TARGETS)
