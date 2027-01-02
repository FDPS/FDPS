CXX ?= g++
CXXFLAGS ?= -std=c++17 -O3 -Wall
PS_PATH ?= -I../../src

all: test

test: main
	./main

main: main.cpp
	$(CXX) $(CXXFLAGS) $(PS_PATH) -o $@ $<

clean:
	rm -f main
