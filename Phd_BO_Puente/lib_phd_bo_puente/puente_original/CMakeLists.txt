
cmake_minimum_required(VERSION 3.5)

project(pablito LANGUAGES CXX)

# Estándar de C++
set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

# Ejecutable con todos los .cpp
add_executable(pablito
    ecdiff.cpp
    rkqc.cpp
    rkutta4.cpp
    funcions.cpp
    sbsl.cpp
    psulsoar.cpp
)

# Carpeta para includes (json.hpp)
include_directories(${CMAKE_SOURCE_DIR}/include)

# Flags comunes
target_compile_options(${PROJECT_NAME} PUBLIC -mlong-double-80 -Wall )

# --- Dependencias por plataforma ---
if (WIN32)
    message(STATUS "Configuring for Windows (MinGW/MSVC)")

    # Para MinGW con quadmath
    target_link_libraries(${PROJECT_NAME} PUBLIC  -mlong-double-80 -lquadmath -v stdc++fs)


elseif(UNIX)
    message(STATUS "Configuring for Linux")

    # Linux con quadmath
    target_link_libraries(${PROJECT_NAME} PUBLIC  -mlong-double-80 -lquadmath -v stdc++fs)


endif()
