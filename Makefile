.DEFAULT_GOAL := all

CXX ?= g++
CC  ?= gcc

TARGET := messenger_pipeline
BUILD_DIR := build

CSPICE_LIB ?= lib/cspice.a
SOFA_LIB   ?= lib/libsofa_c.a
QD_INCLUDE ?= /usr/include
QD_LIBS    ?= -lqd

SHTOOLS_LIBS    ?= -lSHTOOLS -lfftw3 -llapack -lblas -lgfortran
SHTOOLS_LDFLAGS ?= -Llib

CPPFLAGS += -I. -Iinclude -Iinclude/orbit -Iinclude/light-time -I$(QD_INCLUDE)
CFLAGS   += -O2 -Wall -Wextra
CXXFLAGS += -std=c++17 -O2 -Wall -Wextra

ORBIT_C_SOURCES := \
    orbit/dynamics.c \
    orbit/integrator.c

CPP_SOURCES := \
    main.cpp \
    orbit/mercury_gravity.cpp \
    orbit/grav.cpp \
    orbit/orbit_runner.cpp \
    orbit/orbit_fit_runner.cpp \
    light-time/cubic_spline.cpp \
    light-time/eop.cpp \
    light-time/light_time.cpp \
    light-time/model_context.cpp \
    light-time/lt_runner.cpp \
    light-time/spacecraft_ephemeris.cpp \
    light-time/spice.cpp \
    light-time/stations.cpp \
    light-time/time_scales.cpp \
    doppler/observation_reader.cpp \
    doppler/ramp_reader.cpp \
    doppler/ramp_integrator.cpp \
    doppler/frequency.cpp \
    doppler/calculator.cpp \
    doppler/csv_writer.cpp \
    doppler/statistics.cpp \
    doppler/ramped_doppler.cpp

C_OBJECTS   := $(patsubst %.c,$(BUILD_DIR)/%.o,$(ORBIT_C_SOURCES))
CPP_OBJECTS := $(patsubst %.cpp,$(BUILD_DIR)/%.o,$(CPP_SOURCES))
OBJECTS     := $(C_OBJECTS) $(CPP_OBJECTS)
DEPFILES    := $(OBJECTS:.o=.d)

.PHONY: all clean check-deps run plot-fit

all: $(TARGET)
	@rm -f ramped_doppler

check-deps:
	@test -f "$(CSPICE_LIB)" || { echo "Не найдена библиотека $(CSPICE_LIB)"; exit 1; }
	@test -f "$(SOFA_LIB)" || { echo "Не найдена библиотека $(SOFA_LIB)"; exit 1; }
	@test -f "lib/libSHTOOLS.a" || { echo "Не найдена библиотека lib/libSHTOOLS.a"; exit 1; }
	@test -f "$(QD_INCLUDE)/qd/dd_real.h" || { echo "Не найдены заголовки QD: $(QD_INCLUDE)/qd/dd_real.h"; exit 1; }

$(BUILD_DIR)/%.o: %.c | check-deps
	@mkdir -p $(@D)
	$(CC) $(CPPFLAGS) $(CFLAGS) -MMD -MP -c $< -o $@

$(BUILD_DIR)/%.o: %.cpp | check-deps
	@mkdir -p $(@D)
	$(CXX) $(CPPFLAGS) $(CXXFLAGS) -MMD -MP -c $< -o $@

$(TARGET): $(OBJECTS)
	$(CXX) -o $@ $(OBJECTS) \
		$(CSPICE_LIB) $(SOFA_LIB) \
		$(SHTOOLS_LDFLAGS) $(SHTOOLS_LIBS) \
		$(QD_LIBS) -lm

run: all
	./$(TARGET) $(ARGS)

plot-fit:
	python3 doppler/plot_orbit_fit.py --results results

clean:
	rm -rf $(BUILD_DIR) $(TARGET) 

-include $(DEPFILES)
