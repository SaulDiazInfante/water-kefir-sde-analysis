FC = gfortran
FFLAGS ?= -O2 -std=legacy -Wall -Wextra -fcheck=all
MEASUREMENT_SD ?= 1.0
MODULES = numerics.o estimation.o simulation.o data_io.o

.PHONY: all clean test plot r2 refine
all: three_real_ferme compare_models refine_logistic

three_real_ferme: $(MODULES) three_real_ferme.f90
	$(FC) $(FFLAGS) $^ -o $@

estimation.o simulation.o: numerics.o

%.o: src/%.f90
	$(FC) $(FFLAGS) -c $< -o $@

compare_models: data_io.o comparison_likelihood.o compare_models.f90
	$(FC) $(FFLAGS) $^ -o $@

refine_logistic: $(MODULES) refine_logistic.f90
	$(FC) $(FFLAGS) $^ -o $@

tests/test_numerics: $(MODULES) tests/test_numerics.f90
	$(FC) $(FFLAGS) $^ -o $@

tests/test_comparison_likelihood: comparison_likelihood.o tests/test_comparison_likelihood.f90
	$(FC) $(FFLAGS) $^ -o $@

test: three_real_ferme compare_models refine_logistic tests/test_numerics tests/test_comparison_likelihood
	./tests/test_numerics
	./tests/test_comparison_likelihood
	python3 -m unittest discover -s tests -p 'test_*.py'

plot: three_real_ferme
	python3 visualization/render_run.py

r2: compare_models
	@mkdir -p outputs
	@set -eu; \
	  run_dir=$$(mktemp -d outputs/comparison_XXXXXX); \
	  ./compare_models --r2-output "$$run_dir/r_squared.csv" "$(MEASUREMENT_SD)" > "$$run_dir/likelihood.csv"; \
	  printf 'R-squared table saved to %s\n' "$$run_dir/r_squared.csv"; \
	  cat "$$run_dir/r_squared.csv"

refine: refine_logistic
	@mkdir -p outputs
	@set -eu; \
	  run_dir=$$(mktemp -d outputs/refinement_XXXXXX); \
	  ./refine_logistic "$$run_dir/logistic_refinement.csv" | tee "$$run_dir/summary.txt"; \
	  printf 'Refinement study saved to %s\n' "$$run_dir"

clean:
	rm -f three_real_ferme compare_models refine_logistic tests/test_numerics tests/test_comparison_likelihood *.mod *.o
