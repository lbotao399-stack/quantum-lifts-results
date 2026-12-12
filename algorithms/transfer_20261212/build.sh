set -eu
g++ -std=c++17 -O3 -fPIC -shared paths.cpp -o libpaths.so
