# A separate project that uses an INSTALLED abspack, as a user would (run by the CI):
#   cmake --install build --prefix stage
#   cmake -S cpp/tests/consumer -B consumer -DCMAKE_PREFIX_PATH=$PWD/stage
cmake_minimum_required(VERSION 3.18)
project(abspack_consumer C)
find_package(abspack 2 REQUIRED)
add_executable(consumer consumer.c)
target_link_libraries(consumer abspack::abspack)
