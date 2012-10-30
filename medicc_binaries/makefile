################################################################################
# Automatically-generated file. Do not edit!
################################################################################

-include ../makefile.init

RM := rm -rf

# All of the sources participating in the build are defined here
-include sources.mk
-include subdir.mk
-include objects.mk

ifneq ($(MAKECMDGOALS),clean)
ifneq ($(strip $(C++_DEPS)),)
-include $(C++_DEPS)
endif
ifneq ($(strip $(C_DEPS)),)
-include $(C_DEPS)
endif
ifneq ($(strip $(CC_DEPS)),)
-include $(CC_DEPS)
endif
ifneq ($(strip $(CPP_DEPS)),)
-include $(CPP_DEPS)
endif
ifneq ($(strip $(CXX_DEPS)),)
-include $(CXX_DEPS)
endif
ifneq ($(strip $(C_UPPER_DEPS)),)
-include $(C_UPPER_DEPS)
endif
endif

-include ../makefile.defs

# Add inputs and outputs from these tool invocations to the build variables 

# All Target
all: fst_align_log fst_align_std fst_sp_std n_step_composition mle_with_decoding nearest_sequence fst_offset_weights fst_count_paths test productfst fst_std2log pdtintersect


# Tool invocations
#transducer-tools-cpp: $(OBJS) $(USER_OBJS)
#	@echo 'Building target: $@'
#	@echo 'Invoking: GCC C++ Linker'
#	g++  -o"transducer-tools-cpp" $(OBJS) $(USER_OBJS) $(LIBS)
#	@echo 'Finished building target: $@'
#	@echo ' '

fst_library.o: fst_library.cpp
	g++ -c fst_library.cpp -o bin/fst_library.o -lfst -ldl -O3

normalize_alphabet:	normalize_alphabet.cpp fst_library.h fst_library.cpp
	g++ -o bin/normalize_alphabet normalize_alphabet.cpp -lfst -ldl -O3

n_step_composition:	n_step_composition.cpp fst_library.h fst_library.cpp
	g++ -o bin/n_step_composition n_step_composition.cpp -lfst -ldl -O3

fst_align_log:	fst_align_log.cpp
	g++ -o bin/fst_align_log fst_align_log.cpp -lfst -ldl -O3

fst_align_std:	fst_align_std.cpp
	g++ -o bin/fst_align_std fst_align_std.cpp -lfst -ldl -O3

fst_sp_std:	fst_sp_std.cpp fst_library.h fst_library.cpp
	g++ -o bin/fst_sp_std fst_sp_std.cpp -lfst -ldl -O3

mle_with_decoding: mle_with_decoding.cpp fst_library.o
	g++ -o bin/mle_with_decoding mle_with_decoding.cpp -lfst -ldl -O3

nearest_sequence: nearest_sequence.cpp fst_library.o
	g++ -o bin/nearest_sequence nearest_sequence.cpp -lfst -ldl -O3

# fst_treeinf_intersect: ../fst_treeinf_intersect.cpp ../fst_library.h ../fst_library.cpp
# 	g++ -o fst_treeinf_intersect ../fst_treeinf_intersect.cpp -lfst -ldl -O3

# fst_treeinf_find_path: ../fst_treeinf_find_path.cpp ../fst_library.h ../fst_library.cpp
# 	g++ -o fst_treeinf_find_path ../fst_treeinf_find_path.cpp -lfst -ldl -O3

fst_offset_weights:	fst_offset_weights.cpp fst_library.h fst_library.cpp
	g++ -o bin/fst_offset_weights fst_offset_weights.cpp -lfst -ldl -O3

fst_count_paths:	fst_count_paths.cpp fst_library.h fst_library.cpp
	g++ -o bin/fst_count_paths fst_count_paths.cpp -lfst -ldl -O3

test: test.cpp
	g++ -o bin/test test.cpp -lfst -ldl -O3

# fst_randgenweighted: ../fst_randgenweighted.cpp ../fst_library.o
# 	g++ -o fst_randgenweighted ../fst_randgenweighted.cpp -lfst -ldl -O3

productfst: productfst.cpp
	g++ -o bin/productfst productfst.cpp -lfst -ldl -O3

pdtintersect: pdtintersect.cpp
	g++ -o bin/pdtintersect pdtintersect.cpp -lfst -ldl -O3

fst_std2log: fst_std2log.cpp fst_library.o
	g++ -o bin/fst_std2log fst_std2log.cpp -lfst -ldl -O3

real-arc: real-arc.cpp
	g++ -o bin/real-arc.o real-arc.cpp -lfst -ldl -O3

# Other Targets
clean:
	-$(RM) $(OBJS)$(C++_DEPS)$(C_DEPS)$(CC_DEPS)$(CPP_DEPS)$(EXECUTABLES)$(CXX_DEPS)$(C_UPPER_DEPS) transducer-tools-cpp
	-@echo ' '

.PHONY: all clean dependents
.SECONDARY:

-include ../makefile.targets
