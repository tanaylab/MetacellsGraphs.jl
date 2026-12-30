include deps/common.mk

ci: vendored

# The files of metacellsgraphsts which the package vendors: the generated module of its functions file, and the fixture
# set of its metacells template for the tests. They come from the metacellsgraphsts commit which is the second word of
# the first line of vendored/SOURCE. Its second line is the somegraphsts commit which that commit vendors, which must be
# the one SomeGraphs.jl vendors, since the module's fronts import SomeGraphs.jl's names. Use `make fetch_vendored
# METACELLS_GRAPHS_TS_COMMIT=<commit>` to fetch another commit, and `METACELLS_GRAPHS_TS=<clone>` to fetch from another
# clone.
METACELLS_GRAPHS_TS ?= ../metacellsgraphsts
METACELLS_GRAPHS_TS_COMMIT ?= $(shell sed -n '1s/^[^ ]* //p' vendored/SOURCE)
FIXTURE_SETS = metacells_template
FIXTURE_FILES = $(addsuffix /*, $(addprefix test/fixtures/, $(FIXTURE_SETS)))

.PHONY: fetch_vendored
fetch_vendored:
	@set -e -o pipefail; \
	COMMIT=$$(git -C $(METACELLS_GRAPHS_TS) rev-parse --short "$(METACELLS_GRAPHS_TS_COMMIT)"); \
	mkdir -p vendored; \
	git -C $(METACELLS_GRAPHS_TS) show "$$COMMIT:dist/julia/MetacellsGraphsSchema.jl" \
	    > vendored/MetacellsGraphsSchema.jl; \
	for SET in $(FIXTURE_SETS); \
	do rm -rf test/fixtures/$$SET; \
	    mkdir -p test/fixtures/$$SET; \
	    for FILE in $$(git -C $(METACELLS_GRAPHS_TS) ls-tree --name-only "$$COMMIT" scripts/test/$$SET/); \
	    do git -C $(METACELLS_GRAPHS_TS) show "$$COMMIT:$$FILE" > test/fixtures/$$SET/$$(basename $$FILE); \
	    done; \
	done; \
	(echo "metacellsgraphsts $$COMMIT"; \
	    git -C $(METACELLS_GRAPHS_TS) show "$$COMMIT:vendored/SOURCE" | head -n 1; \
	    sha256sum vendored/MetacellsGraphsSchema.jl $(FIXTURE_FILES)) \
	    > vendored/SOURCE

# The check that the vendored files are the ones recorded in vendored/SOURCE.
.PHONY: vendored
vendored: deps/.did.vendored

deps/.did.vendored: vendored/SOURCE vendored/MetacellsGraphsSchema.jl $(FIXTURE_FILES)
	@if ! tail -n +3 vendored/SOURCE | sha256sum --check --quiet; \
	then \
	    echo 'The vendored files differ from vendored/SOURCE (run `make fetch_vendored`).'; \
	    false; \
	fi
	@touch deps/.did.vendored
