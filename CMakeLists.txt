cmake_minimum_required(VERSION 3.18)

project(OpenPEEC
  DESCRIPTION "A quasi-static PEEC (Partial Element Equivalent Circuit) circuit solver"
  LANGUAGES C)

set(CMAKE_C_STANDARD 11)
set(CMAKE_C_STANDARD_REQUIRED ON)

# ── Windows (MSVC) 対応 ──────────────────────────────────────────────
# libm は存在しない (MATH_LIB を空にする)。ソースは UTF-8 (日本語コメント)。
# M_PI 等は _USE_MATH_DEFINES が必要。
if(MSVC)
    add_compile_options(/utf-8)
    add_compile_definitions(_USE_MATH_DEFINES _CRT_SECURE_NO_WARNINGS NOMINMAX)
    set(MATH_LIB "")
else()
    set(MATH_LIB m)
endif()

# OpenMP は任意 (無ければシリアルでビルド : macOS の AppleClang 等)
find_package(OpenMP QUIET)

# output folder
set(CMAKE_RUNTIME_OUTPUT_DIRECTORY ${CMAKE_SOURCE_DIR}/bin)

add_executable(peec
    src/main.c
    src/input_data.c
    src/wire.c
    src/partial.c
    src/gpmode.c
    src/surface.c
    src/volume.c
    src/polygon.c
    src/potential.c
    src/dsurf.c
    src/msurf.c
    src/prism.c
    src/basis.c
    src/spice.c
    src/sparam.c
    src/mtl.c
    src/xsect.c
    src/vfit.c
    src/skin.c
    src/mna.c
    src/lu.c
    src/sparse.c
    src/iterative.c
    src/solve.c
    src/output.c
    src/farfield.c
    src/nearfield.c
    src/igse.c
    src/sat.c
    src/satv.c
    src/transient.c
    src/hmatrix.c
    src/precond.c
    src/utils.c
)

target_include_directories(peec PRIVATE ${PROJECT_SOURCE_DIR}/include)

if(OpenMP_C_FOUND)
    target_link_libraries(peec PRIVATE OpenMP::OpenMP_C)
    message(STATUS "OpenMP が見つかりました。並列ビルドを有効にします。")
else()
    message(STATUS "OpenMP が見つかりません。シリアルでビルドします。")
endif()

target_link_libraries(peec PRIVATE ${MATH_LIB})

# GCC : 浮動小数点の縮約 (a*b+c -> FMA) を禁止して式どおりに評価させる。
# GCC 15.2 (ubuntu-26.04 の既定は -march=x86-64-v3 = AVX2 + FMA) の SLP
# ベクトル化は、FMA 縮約が使えるときに farfield.c の放射ベクトルの累積を
# 誤ってコンパイルし、far.csv / farpw.csv が丸め誤差どころではなく狂った
# (相反判定で 16%〜500%、ループの RCS で 2000 倍)。-ffp-contract=off、
# -fno-tree-slp-vectorize、FMA なしの -march のどれでも正しくなる。
# 縮約を切ると結果が FMA の有無 (CPU / -march) に依存しなくなる利点もある。
# FMA の無い既定の x86-64 では生成コードの意味は変わらない (出力はバイト一致)。
if(CMAKE_C_COMPILER_ID STREQUAL "GNU")
    target_compile_options(peec PRIVATE -ffp-contract=off)
endif()
