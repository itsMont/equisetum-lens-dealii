add_executable(step-01 step-01.cc)
target_include_directories(step-01 PRIVATE ${EQUISETUM_COMMON_DIR})
deal_ii_setup_target(step-01)
