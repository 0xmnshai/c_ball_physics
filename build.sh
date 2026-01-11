#!/bin/bash
set -e

# Clean up previous build
if [ -d "build" ]; then
  rm -rf build
fi

# Create a new build directory
mkdir build
cd build

# Configure and build the project
cmake ..
make

# Run 
./graphic