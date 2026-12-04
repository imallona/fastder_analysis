## fastder-evaluation entrypoints.
##
## The simulation depth sweep, the TDP-43 recount3 example, and the
## cross-depth meta-report. Each pipeline run is one config, selected through
## the FASTDER_EVAL_CONFIG environment variable (the Snakefile reads that, not
## --configfile).
##
## Usage:
##   make submodules         # fetch the fastder and monorail-external submodules
##   make submodules-latest  # move them to the tip of the branch each tracks
##   make sim                # the 10M paper simulation run
##   make simulations        # the full depth sweep: 5M, 10M, 30M, 40M
##   make sim-replicates     # two further draws of the 10M simulation
##   make mjr-sweep          # junction read-support sensitivity, reuses the 10M simulation
##   make sim-unannotated    # the 10M reads aligned without the annotation, fastder alone
##   make threshold-ladder   # the 10M reads over a ladder of coverage thresholds
##   make tdp43              # TDP-43 recount3 showcase: STMN2, clean threshold
##   make tdp43-panel        # TDP-43 recount3 panel: 5 cryptic exons, low threshold
##   make tdp43-ladder       # TDP-43 recount3 over a ladder of thresholds, fastder alone
##   make gtex               # GTEx structural-concordance atlas (genome-wide, fastder only)
##   make gtex-comparison    # GTEx tool comparison (chr19, all three tools)
##   make gtex-smoke         # reduced GTEx run, 12 BigWigs, to validate the path
##   make gtex-threshold-ladder  # one sub-group per tissue over a ladder of coverage thresholds
##   make gtex-pick          # rewrite the gtex configs to cover the configured tissue set (BLOOD BRAIN HEART MUSCLE LIVER LUNG TESTIS ADIPOSE_TISSUE by default)
##   make meta               # render the depth-sweep report (after the runs)
##   make reports            # re-render the figure-feeding reports (PDFs included)
##   make composites         # assemble the two composite figures
##   make figures            # reports then composites
##   make smoke              # quick 2-sample smoke test
##   make all                # simulations, replicates, meta, both tdp43 runs, then gtex
##   make timed-configs      # the configs with reported run times
##   make dryrun             # snakemake -n for the 10M simulation config
##   make unlock             # release a stale snakemake lock
##   make envs               # build every conda environment without running anything
##
## Variables also accept EXTRA, appended to every snakemake call:
##   make sim EXTRA=-n
##
## A local run makes three passes over a config: inputs, then the timed rules
## one at a time, then evaluation and reports.
##
## Cluster runs: add EULER=1 to any target above to submit its rules to Slurm
## through profiles/euler. slurm/ holds the sbatch scripts.
##
## Variables (override on the command line, e.g. make sim CORES=24):
##   CORES        snakemake --cores value (default 12)
##   TIMED_CORES  --cores for the pass that runs the timed rules alone (default 16)
##   PASSES       passes of a timed config to run: prepare, timed, rest
##                (default all three); check verifies a tree prepared elsewhere;
##                untimed fails if a timed rule is left to run
##   QUIET_LOAD   one-minute load under which a timed pass starts (default 2;
##                empty starts it at once). It fails after QUIET_WAIT_S seconds.
##   MEM_MB       memory that the jobs of a local run may declare in total
##                (default 80 percent of the machine)
##   ULIMIT_KB    per-process virtual memory cap in KB, inherited by every
##                job shell (default 104857600, i.e. 100 GB)
##   SCRATCH_DIR  root of the simulated reads and the monorail_light BAM files
##                (default workflow/data)
##   CONDA_ENV    conda env that holds snakemake (default snakemake)
##   CONDA_INIT   conda activation script (default ~/miniconda3/bin/activate)

CORES       ?= 12
ULIMIT_KB   ?= 104857600
CONDA_ENV   ?= snakemake
CONDA_INIT  ?= $(HOME)/miniconda3/bin/activate

## EULER=1 sends every rule to Slurm, e.g. make gtex EULER=1.
EULER ?=
PROFILE_FLAG := $(if $(EULER),--profile $(CURDIR)/profiles/euler,)

## Cores held at once on the cluster; the es_platt share is 208.
## The profile also caps the jobs in the queue at 32; EXTRA="--jobs N" raises it.
EULER_CORE_BUDGET ?= 32

## Local runs start a job only while the declared mem_mb of the running jobs
## stays within MEM_MB. Without /proc/meminfo there is no default and no limit.
MEM_MB ?= $(shell awk '/^MemTotal:/ {print int($$2 / 1024 * 0.8)}' /proc/meminfo 2> /dev/null)
MEM_RESOURCE := $(if $(MEM_MB),mem_mb=$(MEM_MB),)
RESOURCE_FLAG := $(if $(EULER),--resources cores_used=$(EULER_CORE_BUDGET),$(if $(MEM_RESOURCE),--resources $(MEM_RESOURCE),))

## Conda env location. On Euler use project storage: $HOME caps inodes.
CONDA_PREFIX_DIR ?=
CONDA_PREFIX_FLAG := $(if $(CONDA_PREFIX_DIR),--conda-prefix $(CONDA_PREFIX_DIR),)

## Extra snakemake flags, e.g. EXTRA=-n.
EXTRA ?=

WORKFLOW_DIR := workflow

## Activate the snakemake env, unless CONDA_INIT names nothing that exists: an
## already activated environment is then used as it stands. Caps per-process
## virtual memory at 100 GB, which per-job shells inherit.
CONDA_ACTIVATE := $(if $(wildcard $(CONDA_INIT)),source $(CONDA_INIT) && conda activate $(CONDA_ENV) && ,)
SCRATCH_DIR ?=
SCRATCH_ENV := $(if $(SCRATCH_DIR),mkdir -p $(SCRATCH_DIR) && export FASTDER_EVAL_SCRATCH=$(SCRATCH_DIR) && ,)
## The container of run_asimulator mounts the workflow directory only.
SCRATCH_BIND := $(if $(SCRATCH_DIR),--singularity-args "--bind $(SCRATCH_DIR)",)
ACTIVATE := $(CONDA_ACTIVATE) $(SCRATCH_ENV) ulimit -v $(ULIMIT_KB)

SNAKEMAKE := snakemake --cores $(CORES) -p $(PROFILE_FLAG) $(RESOURCE_FLAG) $(CONDA_PREFIX_FLAG) $(SCRATCH_BIND) $(EXTRA)

## Rules whose wall clock is reported.
TIMED_RULES := run_fastder run_fastder_scaling run_derfinder run_grohmm run_megadepth_baseline
## What the timed pass runs: the timed rules, and the record of the machine,
## so its load is the one the timings were taken under.
TIMED_PASS_RULES := $(TIMED_RULES) record_host_info
## Cores for the timed pass: the widest point of the scaling run.
TIMED_CORES ?= 16

## Coverage and junction files of a config, read once so the first timed job
## does not pay for a cold disk. $(1) config file.
define warm_inputs
if [ -d data/fastder/$(basename $(1)) ]; then \
    find data/fastder/$(basename $(1)) -maxdepth 2 -type f \
      \( -name "*.bw" -o -name "*.MM" -o -name "*.RR" \) -exec cat {} + > /dev/null; \
  fi &&
endef

## Timings are taken on a quiet machine: the timed pass waits for the load to
## fall under QUIET_LOAD.
QUIET_LOAD   ?= 2
QUIET_WAIT_S ?= 600
wait_quiet = $(if $(QUIET_LOAD),python3 scripts/wait_quiet.py --below $(QUIET_LOAD) --timeout $(QUIET_WAIT_S) &&,)

## The timed rules, one job at a time: every job of this pass books the one
## timed slot. The greedy scheduler is used because the default one runs its
## solver on every core while a job is being timed. A dry run reads nothing.
## $(1) config file, $(2) snakemake flags.
define timed_pass
$(if $(filter -n --dry-run --dryrun,$(EXTRA)),,$(wait_quiet) $(call warm_inputs,$(1))) \
  snakemake --cores $(TIMED_CORES) -p $(CONDA_PREFIX_FLAG) $(SCRATCH_BIND) $(EXTRA) $(2) \
    --until $(TIMED_PASS_RULES) --scheduler greedy \
    --default-resources timed=1 --resources timed=1 $(MEM_RESOURCE)
endef

## Passes of a timed config. PASSES picks which ones run, so that inputs can
## be prepared on one machine and timed on another.
PASSES ?= prepare timed rest
pass_prepare = $(SNAKEMAKE) $(2) --omit-from $(TIMED_PASS_RULES)
pass_timed = $(call timed_pass,$(1),$(2))
pass_rest = $(SNAKEMAKE) $(2)
## For a tree prepared elsewhere: same commit, and nothing to prepare again.
pass_check = python3 scripts/check_prepared.py --commit-file data/prepared_commit.txt \
    --root data/fastder --subdir $(basename $(1)) --manifest data/prepared_manifest.tsv && \
  ( $(SNAKEMAKE) $(2) --omit-from $(TIMED_PASS_RULES) -n || true ) | python3 scripts/check_prepared.py --plan
## Before a rest pass on the cluster, where a timed rule left to run would be
## a Slurm job of its own.
pass_untimed = ( $(SNAKEMAKE) $(2) -n || true ) | python3 scripts/check_prepared.py --plan --forbid $(TIMED_RULES)
## On the cluster one pass is enough; PASSES=prepare stops it before the
## timed rules.
cluster_pass = $(if $(filter untimed,$(PASSES)),$(pass_untimed) &&) \
  $(if $(filter-out prepare untimed,$(PASSES)),$(pass_rest),$(pass_prepare))

## Deployment flags per config family. The reports reuse them: a config read
## with other flags than it was built with counts as out of date.
DEPLOY_SIMULATION := --use-conda --use-singularity
DEPLOY_RECOUNT3 := --use-conda

## Run one config. Locally in three passes, so that no timed job shares the
## machine: everything upstream of the timed rules, the timed rules alone, then
## the rest. On the cluster the scheduler places the jobs.
## $(1) config file, $(2) snakemake flags.
define run
cd $(WORKFLOW_DIR) && bash -c '$(ACTIVATE) && export FASTDER_EVAL_CONFIG=../config/$(1) && \
  $(if $(EULER),$(call cluster_pass,$(1),$(2)),$(foreach pass,$(PASSES),$(call pass_$(pass),$(1),$(2)) &&) true)'
endef

## Run one config in a single pass. For the configs read for accuracy only:
## no timing is taken from them, so their tool runs share the machine.
## $(1) config file, $(2) snakemake flags.
define run_untimed
cd $(WORKFLOW_DIR) && bash -c '$(ACTIVATE) && export FASTDER_EVAL_CONFIG=../config/$(1) && \
  $(SNAKEMAKE) $(2)'
endef

## Run snakemake targets under one config.
## $(1) config file, $(2) snakemake flags, $(3) targets.
define snake
cd $(WORKFLOW_DIR) && bash -c '$(ACTIVATE) && FASTDER_EVAL_CONFIG=../config/$(1) $(SNAKEMAKE) $(2) $(3)'
endef

.DEFAULT_GOAL := help
.PHONY: help all submodules sim simulations sim-5m sim-30m sim-40m sim-replicates sim-unannotated threshold-ladder tdp43 \
        tdp43-panel tdp43-ladder gtex gtex-comparison gtex-smoke gtex-threshold-ladder gtex-pick meta reports \
        composites figures smoke dryrun unlock envs mjr-sweep submodules-latest memcheck euler \
        timed-configs

help:
	@echo "Targets: submodules submodules-latest sim simulations sim-5m sim-30m sim-40m sim-replicates sim-unannotated threshold-ladder mjr-sweep tdp43 tdp43-panel tdp43-ladder gtex gtex-comparison gtex-smoke gtex-threshold-ladder gtex-pick meta reports composites figures smoke all timed-configs dryrun unlock envs memcheck euler"
	@echo "Variables: CORES=$(CORES) ULIMIT_KB=$(ULIMIT_KB) CONDA_ENV=$(CONDA_ENV) EULER=$(EULER) EULER_CORE_BUDGET=$(EULER_CORE_BUDGET) CONDA_PREFIX_DIR=$(CONDA_PREFIX_DIR) MEM_MB=$(MEM_MB) PASSES=$(PASSES) QUIET_LOAD=$(QUIET_LOAD)"

## Every run the figures and the reported numbers read, then the figures.
## meta only needs the simulation results, so it runs before the tdp43 runs:
## a tdp43 failure then cannot block the cross-depth report.
all: simulations sim-replicates mjr-sweep sim-unannotated threshold-ladder meta \
     tdp43 tdp43-panel tdp43-ladder gtex-comparison gtex gtex-threshold-ladder figures

## Configs whose run times are reported, and configs read for accuracy only.
TIMED_TARGETS    := simulations tdp43 tdp43-panel gtex-comparison gtex
ACCURACY_TARGETS := sim-replicates mjr-sweep sim-unannotated threshold-ladder \
                    tdp43-ladder gtex-threshold-ladder

timed-configs: $(TIMED_TARGETS)

## Cluster side of a split run: the timed configs up to their timed rules,
## then the accuracy-only configs in full. The timed rules follow with
## make timed-configs PASSES="check timed rest", in slurm/02_timed.sh or on a
## copy of workflow/data, workflow/results and workflow/logs. EXTRA=-n lists
## the jobs.
euler:
	$(MAKE) $(TIMED_TARGETS) EULER=1 PASSES=prepare
	$(MAKE) $(ACCURACY_TARGETS) EULER=1
	$(if $(filter -n --dry-run --dryrun,$(EXTRA)),,git rev-parse HEAD > $(WORKFLOW_DIR)/data/prepared_commit.txt)
	$(if $(filter -n --dry-run --dryrun,$(EXTRA)),,python3 $(WORKFLOW_DIR)/scripts/check_prepared.py --write-manifest \
	  --root $(WORKFLOW_DIR)/data/fastder --manifest $(WORKFLOW_DIR)/data/prepared_manifest.tsv)

## Submodules at their recorded commits. A clone leaves them empty.
submodules:
	git submodule update --init --recursive

## Move the fastder pin to the tip of revision. monorail-external stays put.
submodules-latest:
	git submodule update --init --remote workflow/external/fastder
	git submodule status --recursive

simulations: sim sim-5m sim-30m sim-40m

sim:
	$(call run,config_full_simulation.yaml,$(DEPLOY_SIMULATION))

sim-5m:
	$(call run,config_full_simulation_5M.yaml,$(DEPLOY_SIMULATION))

sim-30m:
	$(call run,config_full_simulation_30M.yaml,$(DEPLOY_SIMULATION))

sim-40m:
	$(call run,config_full_simulation_40M.yaml,$(DEPLOY_SIMULATION))

## The 10M simulation drawn again under other seeds.
sim-replicates:
	$(call run_untimed,config_full_simulation_rep2.yaml,$(DEPLOY_SIMULATION))
	$(call run_untimed,config_full_simulation_rep3.yaml,$(DEPLOY_SIMULATION))

## The 10M reads aligned against an index built without the annotation.
## Reuses the simulated reads, so run after sim.
sim-unannotated:
	$(call run_untimed,config_unannotated_alignment.yaml,$(DEPLOY_SIMULATION))

## Coverage threshold ladder for fastder, derfinder and the megadepth baseline.
## Reuses the simulated reads, so run after sim. threshold_choice.csv names
## the threshold with the best exon-level F1.
threshold-ladder:
	$(call run_untimed,config_threshold_ladder.yaml,$(DEPLOY_SIMULATION))

## min_junction_reads sweep, fastder alone. Reuses the 10M data, so run after sim.
mjr-sweep:
	$(call run_untimed,config_min_junction_reads_sweep.yaml,$(DEPLOY_SIMULATION))

## TDP-43 recount3 showcase: a clean single threshold that isolates the STMN2
## cryptic exon. The recount3 backend has no ASimulatoR container step, so no
## --use-singularity.
tdp43:
	$(call run,config_klim_2019_tdp43_recount3.yaml,$(DEPLOY_RECOUNT3))

## TDP-43 recount3 panel: a low single threshold that emits the wider cryptic
## exon panel (STMN2, HDGFL2, ELAVL3, CELF5), recovered via junctions.
tdp43-panel:
	$(call run,config_klim_2019_tdp43_recount3_panel.yaml,$(DEPLOY_RECOUNT3))

## TDP-43 recount3 ladder: fastder at every threshold of a ladder, and the
## range over which each cryptic exon locus separates knockdown from control.
tdp43-ladder:
	$(call run_untimed,config_klim_2019_tdp43_recount3_ladder.yaml,$(DEPLOY_RECOUNT3))

## GTEx structural-concordance atlas: fastder run genome-wide, once per tissue
## sub-group over the recount3 gtex data source, then the per-sub-group
## expressed-region catalogs clustered structurally. fastder only, no
## baselines. The recount3 backend has no ASimulatoR container step, so no
## --use-singularity.
gtex:
	$(call run,config_gtex_concordance.yaml,$(DEPLOY_RECOUNT3))

## GTEx tool comparison: the same sub-groups on chr19 with all three tools,
## for the fastder-versus-baseline runtime and gffcompare comparison.
gtex-comparison:
	$(call run,config_gtex_comparison.yaml,$(DEPLOY_RECOUNT3))

## Reduced GTEx run: 2 tissues, 12 BigWigs, one chromosome. Walks the
## whole gtex path cheaply; run it before make gtex to validate.
gtex-smoke:
	$(call run,config_gtex_smoke.yaml,$(DEPLOY_RECOUNT3))

## GTEx coverage threshold ladder: one sub-group per tissue, chr19, three
## tools. threshold_choice.csv names the threshold with the best exon-level F1
## against the annotation.
gtex-threshold-ladder:
	$(call run_untimed,config_gtex_threshold_ladder.yaml,$(DEPLOY_RECOUNT3))

## Rewrite the recount3.groups block of both GTEx configs to cover the
## listed tissues. Existing tissues keep their sample IDs exactly (so
## already-downloaded BigWigs stay valid); missing tissues are added
## with a deterministic, seeded pick from recount3's GTEx metadata.
## Re-running is idempotent. Override TISSUES, SEED, N_PER_TISSUE or
## SUBGROUPS on the command line if needed.
GTEX_PICK_TISSUES ?= BLOOD BRAIN HEART MUSCLE LIVER LUNG TESTIS ADIPOSE_TISSUE
GTEX_PICK_SEED    ?= 10
GTEX_PICK_N       ?= 40
GTEX_PICK_GROUPS  ?= 8
GTEX_METADATA_DIR := $(WORKFLOW_DIR)/data/recount3
GTEX_RECOUNT3_URL := https://duffel.rail.bio/recount3/human/data_sources/gtex/metadata
GTEX_CONFIGS      := config/config_gtex_comparison.yaml \
                     config/config_gtex_concordance.yaml

gtex-pick:
	mkdir -p $(GTEX_METADATA_DIR)
	@for t in $(GTEX_PICK_TISSUES); do \
	  out="$(GTEX_METADATA_DIR)/$$t.recount_project.tsv"; \
	  if [ ! -f "$$out" ]; then \
	    shard=$$(printf '%s' "$$t" | tail -c 2); \
	    url="$(GTEX_RECOUNT3_URL)/$$shard/$$t/gtex.recount_project.$$t.MD.gz"; \
	    echo "fetching $$t metadata from $$url" >&2; \
	    curl -fSL "$$url" | gunzip -c > "$$out" || { echo "fetch failed for $$t" >&2; exit 1; }; \
	  fi; \
	done
	bash -c '$(ACTIVATE) && \
	  python3 $(WORKFLOW_DIR)/scripts/pick_gtex_samples.py \
	  --tissues $(GTEX_PICK_TISSUES) \
	  --metadata-dir $(GTEX_METADATA_DIR) \
	  --seed $(GTEX_PICK_SEED) \
	  --n-per-tissue $(GTEX_PICK_N) \
	  --subgroups $(GTEX_PICK_GROUPS) \
	  --apply $(GTEX_CONFIGS)'

smoke:
	$(call run,config_quick_light.yaml,$(DEPLOY_SIMULATION))

## Knit the cross-depth report from the config_full_simulation* results.
## Per-run reports (summary.html, benchmarks.html, recount3.html) are produced
## by snakemake inside the run targets above.
meta:
	CONDA_PREFIX_DIR=$(CONDA_PREFIX_DIR) bash $(WORKFLOW_DIR)/scripts/render_meta_report.sh

## Re-render the reports that feed the manuscript figures, emitting a vector PDF
## per figure (dev=c('png','pdf')). Cheap: rmarkdown over the existing results,
## so it needs the per-config runs already done.
reports:
	$(call snake,config_full_simulation.yaml,$(DEPLOY_SIMULATION),render_summary_report render_benchmarks_report)
	$(call snake,config_klim_2019_tdp43_recount3.yaml,$(DEPLOY_RECOUNT3),render_recount3_report render_summary_report)
	$(call snake,config_gtex_concordance.yaml,$(DEPLOY_RECOUNT3),render_gtex_report render_summary_report)
	$(call snake,config_gtex_comparison.yaml,$(DEPLOY_RECOUNT3),render_summary_report)
	CONDA_PREFIX_DIR=$(CONDA_PREFIX_DIR) bash $(WORKFLOW_DIR)/scripts/render_meta_report.sh

## Assemble the two composite figures. The genome-wide config makes REF_GTF
## genome-wide, which the novel-exon count needs.
composites:
	$(call snake,config_gtex_concordance.yaml,$(DEPLOY_RECOUNT3),manuscript_figures)

## Reports then composites.
figures: reports composites

dryrun:
	cd $(WORKFLOW_DIR) && bash -c '$(ACTIVATE) && \
	  FASTDER_EVAL_CONFIG=../config/config_full_simulation.yaml \
	  snakemake --cores $(CORES) --use-conda --use-singularity -n'

unlock:
	cd $(WORKFLOW_DIR) && bash -c '$(ACTIVATE) && snakemake --unlock'

## Build one config's conda envs without running a rule.
CONFIG ?= config_full_simulation.yaml

envs:
	cd $(WORKFLOW_DIR) && bash -c '$(ACTIVATE) && \
	  FASTDER_EVAL_CONFIG=../config/$(CONFIG) \
	  $(SNAKEMAKE) --use-conda --use-singularity --conda-create-envs-only'

## Rules of one finished config whose peak memory exceeded their mem_mb.
memcheck:
	python3 $(WORKFLOW_DIR)/scripts/check_declared_memory.py \
	  --rules $(WORKFLOW_DIR)/rules \
	  --benchmarks $(WORKFLOW_DIR)/logs/benchmarks/$(basename $(CONFIG))
