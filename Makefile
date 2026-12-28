# Compilatore e opzioni (sovrascrivibili da riga di comando, es. make CC=gcc OPT="-O3 -fopenmp")
ifeq ($(origin CC),default)
CC := gcc
endif
OPT      ?= -O3
CPPFLAGS := -Iinclude -MMD -MP
CFLAGS   := -std=c11 -Wall -Wextra $(OPT)
LDFLAGS  ?=
LDLIBS   := -lm

# Directory e file
SRC_DIR   := source
BUILD_DIR := build
TEST_DIR  := tests

TARGET    := simulazione
SRCS      := $(wildcard $(SRC_DIR)/*.c)
OBJS      := $(patsubst $(SRC_DIR)/%.c,$(BUILD_DIR)/%.o,$(SRCS))
TEST_BIN  := $(BUILD_DIR)/test_geometry
DEPS      := $(OBJS:.o=.d) $(TEST_BIN).d

.PHONY: all run debug test submit clean

all: $(TARGET)

# Link dell'eseguibile finale
$(TARGET): $(OBJS)
	$(CC) $(CFLAGS) $(LDFLAGS) -o $@ $^ $(LDLIBS)

# Compilazione dei sorgenti in file oggetto dentro build/
$(BUILD_DIR)/%.o: $(SRC_DIR)/%.c | $(BUILD_DIR)
	$(CC) $(CPPFLAGS) $(CFLAGS) -c -o $@ $<

# Creazione automatica della cartella build/
$(BUILD_DIR):
	mkdir -p $(BUILD_DIR)

# Esecuzione locale (sul cluster lancia ./simulazione tramite script di job, non dal login node)
run: $(TARGET)
	./$(TARGET)

# Compilazione in modalita' debug (senza ottimizzazioni e con simboli per gdb)
debug:
	$(MAKE) clean
	$(MAKE) OPT="-O0 -g" all

# Compilazione ed esecuzione del test sulla geometria
test: $(TEST_BIN)
	./$(TEST_BIN)

$(TEST_BIN): $(TEST_DIR)/test_geometry.c $(BUILD_DIR)/geometry.o | $(BUILD_DIR)
	$(CC) $(CPPFLAGS) $(CFLAGS) $(LDFLAGS) -o $@ $^ $(LDLIBS)

# Compila, crea logs/ e invia il job SLURM sul cluster
submit: $(TARGET)
	mkdir -p logs
	sbatch job.slurm

# Pulizia dei file generati dalla compilazione
clean:
	rm -rf $(BUILD_DIR) $(TARGET)

-include $(DEPS)
