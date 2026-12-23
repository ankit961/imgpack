# Builds libimgpack.so for an Android app.
# 1. In the app module's build.gradle, inside android { }:
#        externalNativeBuild { cmake { path "<path to>/imgpack/android/CMakeLists.txt" } }
# 2. Copy ImgPack.java into the app as src/main/java/imgpack/ImgPack.java (keep the package name "imgpack").
cmake_minimum_required(VERSION 3.13)
project(imgpack C)
add_library(imgpack SHARED ../imgpack.c imgpack_jni.c)
target_include_directories(imgpack PRIVATE ..)
target_compile_options(imgpack PRIVATE -O2 -fvisibility=hidden)
# 16 KB memory pages, which newer Android devices use
target_link_options(imgpack PRIVATE -Wl,-z,max-page-size=16384)
