add_library( opaqueltestsimsobj OBJECT
  # Append each .cc file
  Opaqueltestsims.cc
  LiquidONtupleProc.cc
)

target_include_directories( opaqueltestsimsobj PUBLIC
  $<BUILD_INTERFACE:${OPAQUELTESTSIMS_INCLUDE_DIR}>
  $<INSTALL_INTERFACE:include>)

file(COPY include/ DESTINATION ${OPAQUELTESTSIMS_INCLUDE_DIR})

add_executable(opaqueltestsims opaqueltestsims.cpp)
target_link_libraries(opaqueltestsims PUBLIC 
  opaqueltestsimsobj ${Ratpac_LIBRARIES} ${ROOT_LIBRARIES} ${Geant4_LIBRARIES})

set_target_properties(opaqueltestsimsobj opaqueltestsims
    PROPERTIES
    ARCHIVE_OUTPUT_DIRECTORY ${OPAQUELTESTSIMS_LIBRARY_DIR}
    LIBRARY_OUTPUT_DIRECTORY ${OPAQUELTESTSIMS_LIBRARY_DIR})

install(TARGETS opaqueltestsimsobj opaqueltestsims
    LIBRARY DESTINATION lib
    ARCHIVE DESTINATION lib
    RUNTIME DESTINATION bin)

install(DIRECTORY ${OPAQUELTESTSIMS_INCLUDE_DIR}
    DESTINATION ${CMAKE_INSTALL_PREFIX})
