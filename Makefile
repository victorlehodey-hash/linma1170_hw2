CC      = gcc
CFLAGS  = -std=c99 -Wall -Wextra -O3 -fPIC -Iinclude
LDLIBS  = -lm

# make NATIVE=1 : optimise pour le processeur de cette machine (vectorisation
# AVX...). Plus rapide, mais les executables ne tournent que sur un processeur
# compatible : a ne pas utiliser pour un binaire distribue.
ifeq ($(NATIVE),1)
CFLAGS += -march=native
endif

# make OMP=1 : assemblage de U et V en parallele (OpenMP). Par defaut le code
# reste sequentiel, pour une comparaison equitable avec LAPACK sur 1 coeur.
ifeq ($(OMP),1)
CFLAGS += -fopenmp
LDLIBS += -fopenmp
else
CFLAGS += -Wno-unknown-pragmas
endif

# Bibliotheque partagee pour Python (ctypes, comme dans TP_CSR/interface.py)
ifeq ($(shell uname),Darwin)
LIBSVD  = libsvd.dylib
else
LIBSVD  = libsvd.so
endif

SRC_DIR = src
OBJ_DIR = obj
BIN_DIR = bin
SRC  = $(wildcard $(SRC_DIR)/*.c)
OBJ  = $(patsubst $(SRC_DIR)/%.c,$(OBJ_DIR)/%.o,$(SRC))
DEPS = $(wildcard include/*.h)

TESTS = $(BIN_DIR)/test_svd $(BIN_DIR)/test_etapes
BENCH = $(BIN_DIR)/bench_svd

all: $(LIBSVD) $(TESTS) $(BENCH)

$(LIBSVD): $(OBJ)
	$(CC) -shared -o $@ $^ $(LDLIBS)

$(OBJ_DIR)/%.o: $(SRC_DIR)/%.c $(DEPS) | $(OBJ_DIR)
	$(CC) $(CFLAGS) -c $< -o $@

$(BIN_DIR)/%: tests/%.c $(OBJ) $(DEPS) | $(BIN_DIR)
	$(CC) $(CFLAGS) -o $@ $< $(OBJ) $(LDLIBS)

$(OBJ_DIR) $(BIN_DIR):
	mkdir -p $@

# Tests : programme de l'enonce (section 7) + un test par etape
test: $(TESTS)
	./$(BIN_DIR)/test_etapes
	./$(BIN_DIR)/test_svd 5 4
	./$(BIN_DIR)/test_svd 4 5
	./$(BIN_DIR)/test_svd 1 7
	./$(BIN_DIR)/test_svd 7 1
	./$(BIN_DIR)/test_svd 300 200

# Temps par phase en C, sans Python (section 4, performances)
bench: $(BENCH)
	./$(BIN_DIR)/bench_svd

# Validation et performances (section 4) : tableaux et figures dans resultats/
validation: $(LIBSVD)
	python3 scripts/validation.py

performances: $(LIBSVD)
	python3 scripts/performances.py

# Application (section 5) : qui a ecrit ? pages dans data/ecritures/
application: $(LIBSVD)
	python3 scripts/application.py

# Qui a ecrit cette page ?   make qui FICHIER="chemin/vers/page.pdf"
qui: $(LIBSVD) 
	python3 scripts/qui_a_ecrit.py "$(FICHIER)"

clean:
	rm -rf $(OBJ_DIR) $(BIN_DIR) libsvd.so libsvd.dylib scripts/__pycache__

.PHONY: all test bench validation performances application qui clean
