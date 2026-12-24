file(GLOB cpu_source_files "${CMAKE_CURRENT_SOURCE_DIR}/*.cpp")

foreach (SRCFILE IN LISTS cpu_source_files)
    get_filename_component(EXE ${SRCFILE} NAME_WLE)
    message(STATUS "Target = ${EXE}")
    add_executable(${EXE} ${EXE}.cpp)
    target_link_libraries(${EXE} PRIVATE SZ3)
    # Ask for the binary rather than spelling out where it lands: a multi-config generator puts it
    # under a per-config subdirectory, and the install then cannot find it.
    if (SZ3_INSTALL AND (EXE STREQUAL "sz3" OR EXE STREQUAL "sz3_smoke_test"))
        install(PROGRAMS $<TARGET_FILE:${EXE}> TYPE BIN)
    endif ()

endforeach ()

if (BUILD_TESTING AND SZ3_IS_TOP_LEVEL)
    add_test(NAME SZ3_CLI_Metadata
            COMMAND ${CMAKE_COMMAND} -DSZ3=$<TARGET_FILE:sz3>
                    -DINPUT=${CMAKE_CURRENT_SOURCE_DIR}/testfloat_8_8_128.dat
                    -DWORK=${CMAKE_CURRENT_BINARY_DIR}/cli_metadata
                    -P ${PROJECT_SOURCE_DIR}/tools/test/cli_metadata.cmake)
endif ()

#add_subdirectory(demo)
