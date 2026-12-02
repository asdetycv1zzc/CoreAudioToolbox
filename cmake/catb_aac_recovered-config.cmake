# The archive has no target-DLL, Ghidra or analysis-log dependency.
include(CMakeFindDependencyMacro)
find_dependency(Threads)
include("${CMAKE_CURRENT_LIST_DIR}/catb_aac_recovered-targets.cmake")
