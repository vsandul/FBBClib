cmake_minimum_required(VERSION 3.16)
project(FBBClib LANGUAGES CXX)

include(GNUInstallDirs)

add_library(fbbc SHARED src/fbbc-lib.cpp)
add_library(FBBClib::fbbc ALIAS fbbc)
target_compile_features(fbbc PUBLIC cxx_std_17)
target_include_directories(fbbc PUBLIC
    "$<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>"
    "$<INSTALL_INTERFACE:${CMAKE_INSTALL_INCLUDEDIR}>"
)
set_target_properties(fbbc PROPERTIES
    CXX_EXTENSIONS OFF
    PREFIX lib
    WINDOWS_EXPORT_ALL_SYMBOLS ON
)

install(TARGETS fbbc EXPORT FBBClibTargets
    ARCHIVE DESTINATION "${CMAKE_INSTALL_LIBDIR}"
    LIBRARY DESTINATION "${CMAKE_INSTALL_LIBDIR}"
    RUNTIME DESTINATION "${CMAKE_INSTALL_BINDIR}"
)
install(FILES include/fbbc-lib.h DESTINATION "${CMAKE_INSTALL_INCLUDEDIR}")
install(EXPORT FBBClibTargets
    FILE FBBClibConfig.cmake
    NAMESPACE FBBClib::
    DESTINATION "${CMAKE_INSTALL_LIBDIR}/cmake/FBBClib"
)

include(CTest)
if(BUILD_TESTING)
    add_executable(fbbc-detector-test tests/detector.cpp)
    target_link_libraries(fbbc-detector-test PRIVATE FBBClib::fbbc)
    add_test(NAME fbbc-detector COMMAND fbbc-detector-test)
endif()
