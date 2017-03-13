################################################################################
# Automatically-generated file. Do not edit!
################################################################################

-include ../makefile.init

RM := rm -rf
FST_LIB = /usr/local/lib/fst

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
all: pdtintersect fst_align_log fst_align_std fst_sp_std fst_align_log_ngram fst_align_log_ngram_pairwise normalize_alphabet


# Tool invocations
#transducer-tools-cpp: $(OBJS) $(USER_OBJS)
#	@echo 'Building target: $@'
#	@echo 'Invoking: GCC C++ Linker'
#	g++  -o"transducer-tools-cpp" $(OBJS) $(USER_OBJS) $(LIBS)
#	@echo 'Finished building target: $@'
#	@echo ' '

fst_library: fst_library.cpp
	g++ -c fst_library.cpp -o fst_library.o -lfst -ldl -O3

pdtintersect: pdtintersect.cpp
	g++ -o pdtintersect pdtintersect.cpp -lfst -ldl -O3

fst_align_log: fst_align_log.cpp
	g++ -o fst_align_log fst_align_log.cpp -lfst -ldl -O3

fst_align_log_ngram: fst_align_log_ngram.cpp
	g++ -o fst_align_log_ngram fst_align_log_ngram.cpp -lfst -ldl -O3

fst_align_log_ngram_pairwise: fst_align_log_ngram_pairwise.cpp
	g++ -o fst_align_log_ngram_pairwise fst_align_log_ngram_pairwise.cpp -lfst -ldl -lfstfar -O3 -L $(FST_LIB)

fst_align_std: fst_align_std.cpp fst_library.h fst_library.cpp
	g++ -o fst_align_std fst_align_std.cpp -lfst -ldl -O3

fst_sp_std: fst_sp_std.cpp fst_library.h fst_library.cpp
	g++ -o fst_sp_std fst_sp_std.cpp -lfst -ldl -O3

normalize_alphabet: normalize_alphabet.cpp fst_library.h fst_library.cpp
	g++ -o normalize_alphabet normalize_alphabet.cpp -lfst -ldl -O3


# Other Targets
clean:
	-$(RM) $(OBJS)$(C++_DEPS)$(C_DEPS)$(CC_DEPS)$(CPP_DEPS)$(EXECUTABLES)$(CXX_DEPS)$(C_UPPER_DEPS) transducer-tools-cpp
	-@echo ' '

.PHONY: all clean dependents
.SECONDARY:

-include ../makefile.targets
