#!/bin/bash
# Reproduces every result of the pilot design study, from the public data to the summary tables, figures and manuscript.
# Usage: W=<work dir> bash reproduce.sh
#        W=<work dir> STEPS="panelsize panels design" JOBS=8 JOB_THREADS=10 bash reproduce.sh
# Steps, in order: build data ingest panelsize panels design control patients shallow cost downstream report
# The work dir needs about 250 GB. Every step skips work that is already complete (.done markers).
# Inputs not downloaded here: ref/ holds the reference atlases (z-scores of the genome-wide K562 screen,
# RPE1, HepG2, Jurkat, HCT116 and HEK293T on a common gene set), built with the perturb-impute
# repository (README, "Full pipeline from the public atlases", steps 1 and 6: preprocess pb/z, orion-ingest, panelimp subset).
# Parallel steps (panelsize, panels, design, control, patients, shallow, cost) run one process per dataset:
#   JOBS          processes at a time (default 8)
#   JOB_THREADS   threads per improve process (default 10)
#   PANEL_THREADS threads per panel process (default 8)
#   THREADS       threads of the sequential steps (ingest, thinning; default 60)
# The panel size K is chosen in step panelsize and read from $OUT/panel_k.txt by every later step.
# Every .done marker after panelsize holds the K it was made with: a different K in panel_k.txt reruns the later steps.
set -euo pipefail
W=${W:-$PWD}; cd "$W"
SRC=$(cd "$(dirname "$0")/.." && pwd)
BIN=${BIN:-$SRC/target/release/pgen}
OUT=${OUT:-final}
PY=${PYTHON:-python3}
export RAYON_NUM_THREADS=${THREADS:-60}
JOBS=${JOBS:-8}; JOB_THREADS=${JOB_THREADS:-10}; PANEL_THREADS=${PANEL_THREADS:-8}
TIMEV=${TIMEV:-/usr/bin/time -v}
STEPS=${STEPS:-"build data ingest panelsize panels design control patients shallow cost downstream extend findings report"}
COSTSCREENS="K562_CRISPRa drug_MCF7 drug_A549 drug_K562 KOLF_strong"
NICE="nice -n 10"
U=ref/gwps.genes.tsv
REFSCREENS="RPE1=ref/m_rpe1 HepG2=ref/m_hepg2 Jurkat=ref/m_jurkat HCT116=ref/m_hct116 HEK293T=ref/m_hek293t"
SCREENS="$REFSCREENS KOLF_strong=z2/KOLF_strong CD4T_Rest=z2/CD4T_Rest CD4T_Stim8hr=z2/CD4T_Stim8hr CD4T_Stim48hr=z2/CD4T_Stim48hr drug_MCF7=z2/drug_MCF7 drug_A549=z2/drug_A549 K562_CRISPRa=z2/K562_CRISPRa drug_K562=z2/drug_K562"
# further test datasets: UPR screen in K562 (Adamson), melanoma knockout screen in three conditions (Frangieh),
# CRISPRi and CRISPRa in iPSC-derived neurons (Tian), KOLF2.1J iPSC chromatin and metabolic sublibraries
EXTSCREENS=${EXTSCREENS:-"K562_UPR=z2/K562_UPR melanoma_KO_Control=z2/melanoma_KO_Control melanoma_KO_IFN=z2/melanoma_KO_IFN melanoma_KO_Coculture=z2/melanoma_KO_Coculture neuron_CRISPRi=z2/neuron_CRISPRi neuron_CRISPRa=z2/neuron_CRISPRa KOLF_chrom=z2/KOLF_chrom KOLF_metab=z2/KOLF_metab"}
# datasets with fewer than 100 perturbations outside the test targets: largest calibration set of 50
SMALL=" K562_UPR neuron_CRISPRa KOLF_chrom KOLF_metab "
# datasets of the pre-specified published findings (source_data/pilot_design/findings/findings.tsv)
FINDSCREENS="RPE1=ref/m_rpe1 HepG2=ref/m_hepg2 Jurkat=ref/m_jurkat HCT116=ref/m_hct116 HEK293T=ref/m_hek293t KOLF_strong=z2/KOLF_strong CD4T_Stim48hr=z2/CD4T_Stim48hr drug_MCF7=z2/drug_MCF7 drug_A549=z2/drug_A549 K562_CRISPRa=z2/K562_CRISPRa drug_K562=z2/drug_K562 $EXTSCREENS"
# panel sizes of the leave-one-reference-out curve
PSBUDGETS=25,50,75,100,150,200,250,300,400,500,600,700,800,1000,1200,1500
mkdir -p data z2 "$OUT"/panels "$OUT"/jobs logs
has(){ case " $STEPS " in *" $1 "*) return 0;; *) return 1;; esac; }

# shallow-sequencing arms of a screen: p=prefix for every thinning level present
shl(){ v=""; for p in 0.05 0.1 0.2 0.3 0.5; do [ -f z2s/$p/$1.z.f32 ] && v="$v,$p=z2s/$p/$1"; done; echo ${v#,}; }

# one job: STEP:NAME=PREFIX. Skips when its marker holds the current K, writes logs/STEP_NAME.log, writes the marker on success.
job(){
  local step=${1%%:*} s=${1#*:}; local n=${s%%=*}
  local d="$OUT/jobs/$step.$n.done" log="logs/${step}_$n.log"
  [ "$step" = patients ] && d="$OUT/$n.done"
  [ -f "$d" ] && [ "$(cat "$d")" = "${K:-}" ] && return 0
  local rc
  # errexit is ignored inside a condition, so the subshell runs with set -e outside any if or && list
  set +e
  (
    set -euo pipefail
    export RAYON_NUM_THREADS=$JOB_THREADS
    case $step in
      panelsize)
        # leave one reference out: panel on the other reference datasets (same cell type left out by name), scored on the held-out one
        export RAYON_NUM_THREADS=$PANEL_THREADS
        env FIXEDEVAL=1 RESTRICT=1 ALPHAS=0.1 PANELSET=multi BUDGETS=$PSBUDGETS $NICE $BIN panel ref "$OUT"/panelsize/$n 2500 $s ;;
      panel|panel_cost)
        # greedy MMSE panel of K genes over the atlases of other cell types, among genes measured in the screen.
        # The greedy order does not depend on the largest size, so a complete earlier panels.tsv with at least K ranks is reused.
        export RAYON_NUM_THREADS=$PANEL_THREADS
        if [ $step = panel ]; then pd="$OUT"/panel_$n; m=multi; od="$OUT"/panels; cost=""
        else pd="$OUT"/panel_cost_$n; m=multi_cost; od="$OUT"/panels_cost; cost=COST=z2s/share/$n.ctrl.tsv; fi
        have=0
        [ -f "$pd"/panels.tsv ] && have=$(awk -F"\t" -v m=$m '$3==m && $4+0>x {x=$4+0} END {print x+0}' "$pd"/panels.tsv)
        if [ "$have" -lt "$K" ]; then
          env RESTRICT=1 ALPHAS=0.1 BUDGETS=$PBUDGETS $cost $NICE $BIN panel ref "$pd" 2500 $s
        else echo "reusing $pd/panels.tsv ($have ranks of $m)"; fi
        awk -F"\t" -v m=$m -v k=$K '$3==m && $4<=k {print $4"\t"$5}' "$pd"/panels.tsv | (printf "rank\tgene_symbol\n"; cat) > "$od"/$n.tsv.tmp
        [ $(($(wc -l < "$od"/$n.tsv.tmp) - 1)) -gt 0 ]
        mv "$od"/$n.tsv.tmp "$od"/$n.tsv; echo $K > "$od"/$n.k ;;
      design)
        # three splits, pilots of 25 to 400 perturbations, the method and every comparator
        env PANELDIR="$OUT"/panels EXTRA=1 $TIMEV $NICE $BIN improve ref "$OUT"/design 3 2500 $s ;;
      control)
        # test targets removed from every atlas before the reference second moments are computed
        env PANELDIR="$OUT"/panels EXCL=1 NOBASE=1 NPILOT=100 $NICE $BIN improve ref "$OUT"/excl 3 2500 $s ;;
      patients)
        env PANELDIR="$OUT"/panels EXTRA=1 $NICE $BIN improve ref "$OUT"/$n 10 2500 $s ;;
      shallow)
        env SHALLOW=$(shl $n) ONLY_SHALLOW=1 NOBASE=1 PANELDIR="$OUT"/panels $NICE $BIN improve ref "$OUT"/shallow 3 2500 $s ;;
      design_cost)
        env PANELDIR="$OUT"/panels_cost $NICE $BIN improve ref "$OUT"/design_cost 3 2500 $s ;;
      design_ext)
        env PANELDIR="$OUT"/panels EXTRA=1 $TIMEV $NICE $BIN improve ref "$OUT"/design_ext 3 2500 $s ;;
      dumpf)
        # ten splits, largest calibration set (100, or 50 in the small datasets), for the published findings
        np=100; case "$SMALL" in *" $n "*) np=50;; esac
        env PANELDIR="$OUT"/panels EXTRA=1 NPILOT=$np DUMP="$OUT"/dumpF $NICE $BIN improve ref "$OUT"/dumpF_tab 10 2500 $s ;;
      dump)
        # profiles of the test perturbations (replicates and predictions with 100 calibration perturbations) for the downstream analyses
        reps=3; case $n in luoma|feline) reps=10;; esac
        env PANELDIR="$OUT"/panels EXTRA=1 NPILOT=100 DUMP="$OUT"/dump $NICE $BIN improve ref "$OUT"/dump_tab $reps 2500 $s ;;
      *) echo "unknown job $step" >&2; exit 2 ;;
    esac
  ) > "$log" 2>&1
  rc=$?
  set -e
  if [ $rc -ne 0 ]; then echo "FAILED $step $n, exit $rc (log $W/$log)" >&2; return 1; fi
  echo "${K:-}" > "$d"
}
export -f job shl
export W OUT BIN NICE TIMEV JOB_THREADS PANEL_THREADS PSBUDGETS SMALL

# prun STEP SPEC...: job STEP:SPEC for every SPEC, JOBS at a time; exits the script if any job failed
prun(){
  local step=$1; shift
  [ $# -gt 0 ] || return 0
  if ! printf "$step:%s\n" "$@" | xargs -P "$JOBS" -I{} bash -c 'job "$1"' _ {}; then
    echo "step $step: at least one job failed, see the FAILED lines above" >&2; exit 1
  fi
}

# panel size K from step panelsize, and the panel sizes evaluated by the panel command (largest size >= K)
# step markers: done when the marker holds the current K
stepdone(){ [ -f "$OUT/$1.done" ] && [ "$(cat "$OUT/$1.done")" = "${K:-}" ]; }
markdone(){ echo "${K:-}" > "$OUT/$1.done"; }
need_k(){
  [ -s "$OUT"/panel_k.txt ] || { echo "$OUT/panel_k.txt missing: run step panelsize first" >&2; exit 1; }
  K=$(tr -d '[:space:]' < "$OUT"/panel_k.txt)
  case $K in ''|*[!0-9]*) echo "$OUT/panel_k.txt does not hold an integer" >&2; exit 1;; esac
  PBUDGETS=$(printf '%s\n' 100 200 "$K" 1000 | sort -nu | paste -sd, -)
  export K PBUDGETS
}

if has build; then (cd "$SRC" && cargo build --release); fi

if has data; then
  cd data
  # scPerturb harmonised screens (Zenodo 13350497): Norman 2019 CRISPRa K562, sci-Plex 3 drugs
  for f in NormanWeissman2019_filtered SrivatsanTrapnell2020_sciplex3; do
    [ -f $f.done ] || { curl -sfL -C - --retry 20 --retry-all-errors -o $f.h5ad https://zenodo.org/api/records/13350497/files/$f.h5ad/content && touch $f.done; }
  done
  # KOLF2.1J iPSC CRISPRi, genome-wide strong perturbations (Figshare+ 27261219)
  [ -f KOLF_strong.h5ad.done ] || { curl -sfL -C - --retry 20 -o KOLF_strong.h5ad https://ndownloader.figshare.com/files/64650852 && touch KOLF_strong.h5ad.done; }
  # further test datasets (scPerturb): Adamson 2016 UPR screen, Frangieh 2021 melanoma, Tian 2021 neurons
  for f in AdamsonWeissman2016_GSM2406681_10X010 FrangiehIzar2021_RNA TianKampmann2021_CRISPRi TianKampmann2021_CRISPRa; do
    [ -f $f.done ] || { curl -sfL -C - --retry 20 --retry-all-errors -o $f.h5ad https://zenodo.org/api/records/13350497/files/$f.h5ad/content && touch $f.done; }
  done
  # KOLF2.1J iPSC CRISPRi, chromatin modifier and metabolic enzyme sublibraries (Figshare+ 27261219)
  [ -f KOLF_chrom.h5ad.done ] || { curl -sfL -C - --retry 20 -o KOLF_chrom.h5ad https://ndownloader.figshare.com/files/64680606 && touch KOLF_chrom.h5ad.done; }
  [ -f KOLF_metab.h5ad.done ] || { curl -sfL -C - --retry 20 -o KOLF_metab.h5ad https://ndownloader.figshare.com/files/64680708 && touch KOLF_metab.h5ad.done; }
  # primary CD4 T cells, genome-wide CRISPRi, pseudobulk by guide, donor and condition (Zhu et al.)
  [ -f tcell_pb.done ] || { curl -sfL -C - --retry 20 -o tcell_pb.h5ad https://genome-scale-tcell-perturb-seq.s3.amazonaws.com/marson2025_data/GWCD4i.pseudobulk_merged.h5ad && touch tcell_pb.done; }
  # FELINE trial, ribociclib and letrozole, GEO GSE158724
  mkdir -p feline; G=https://ftp.ncbi.nlm.nih.gov/geo/series/GSE158nnn/GSE158724/suppl
  for f in GSE158724_10x.counts.txt.gz GSE158724_10x.cell_types.txt.gz; do [ -s feline/$f ] || curl -sfL --retry 20 -o feline/$f $G/$f; done
  # Luoma et al. 2022, neoadjuvant nivolumab, PBMC, GEO GSE200996
  mkdir -p luoma; G=https://ftp.ncbi.nlm.nih.gov/geo/series/GSE200nnn/GSE200996
  [ -s luoma/GSE200996_CD45.PBMC.single.cell.meta.data.txt.gz ] || curl -sfL --retry 20 -o luoma/GSE200996_CD45.PBMC.single.cell.meta.data.txt.gz $G/suppl/GSE200996_CD45.PBMC.single.cell.meta.data.txt.gz
  for gsm in $(seq 6048235 6048246); do
    ls luoma/GSM${gsm}_*_GEX_sc_PBMC.h5 >/dev/null 2>&1 && continue
    S=https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM6048nnn/GSM$gsm/suppl
    f=$(curl -sfL $S/ | grep -o "GSM${gsm}_[^\"]*_GEX_sc_PBMC.h5" | head -1); curl -sfL --retry 20 -o luoma/$f $S/$f
  done
  cd "$W"
fi

if has ingest; then
  # per perturbation (or patient and cell type), two halves of the cells, z-scores against control cells
  [ -f z2/K562_CRISPRa.z.f32 ] || $NICE $BIN ingest data/NormanWeissman2019_filtered.h5ad plain "" "" 0 $U z2/K562_CRISPRa
  [ -f z2/drug_MCF7.z.f32 ] || $NICE $BIN ingest data/SrivatsanTrapnell2020_sciplex3.h5ad drug cell_line "" 0 $U z2/drug
  [ -f z2/KOLF_strong.z.f32 ] || env XKEY=layers/counts PCOL=gene_target CTL=NTC $NICE $BIN stream data/KOLF_strong.h5ad "" channel $U z2/KOLF_strong
  [ -f z2/melanoma_KO_IFN.z.f32 ] || $NICE $BIN ingest data/FrangiehIzar2021_RNA.h5ad melanoma perturbation_2 "" 0 $U z2/melanoma_KO
  [ -f z2/neuron_CRISPRi.z.f32 ] || $NICE $BIN ingest data/TianKampmann2021_CRISPRi.h5ad plain "" batch 1 $U z2/neuron_CRISPRi
  [ -f z2/neuron_CRISPRa.z.f32 ] || $NICE $BIN ingest data/TianKampmann2021_CRISPRa.h5ad plain "" batch 1 $U z2/neuron_CRISPRa
  [ -f z2/K562_UPR.z.f32 ] || $NICE $BIN ingest data/AdamsonWeissman2016_GSM2406681_10X010.h5ad adamson "" "" 0 $U z2/K562_UPR
  for k in chrom metab; do
    [ -f z2/KOLF_$k.z.f32 ] || env XKEY=layers/counts PCOL=gene_target CTL=NTC $NICE $BIN stream data/KOLF_$k.h5ad "" channel $U z2/KOLF_$k
  done
  [ -f z2/CD4T_Rest.z.f32 ] || $NICE $BIN tcell data/tcell_pb.h5ad $U z2/CD4T
  [ -f z2/feline.z.f32 ] || zcat data/feline/GSE158724_10x.counts.txt.gz | $NICE $BIN patient ref/universe.txt S z2/feline 20
  [ -f data/luoma/meta.txt ] || zcat data/luoma/GSE200996_CD45.PBMC.single.cell.meta.data.txt.gz > data/luoma/meta.txt
  [ -f z2/luoma.z.f32 ] || $NICE $BIN luoma data/luoma/meta.txt ref/universe.txt B1 z2/luoma 20 $(ls data/luoma/GSM*_GEX_sc_PBMC.h5)
fi

if has panelsize; then
  # panel size: leave one reference dataset out, mean ratio over the five folds, one-standard-error rule
  if ! stepdone panelsize; then
    mkdir -p "$OUT"/panelsize
    prun panelsize $REFSCREENS
    $PY "$SRC"/pipeline/panelsize.py "$OUT" | tee logs/panelsize.log
    markdone panelsize
  fi
fi

if has panels; then
  # K-gene panel of each screen and cohort (13 screens, FELINE, Luoma)
  need_k
  prun panel $SCREENS feline=z2/feline luoma=z2/luoma
fi

if has design; then
  need_k
  stepdone design || { prun design $SCREENS; markdone design; }
fi

if has control; then
  need_k
  stepdone excl || { prun control $SCREENS; markdone excl; }
fi

if has patients; then
  need_k
  prun patients feline=z2/feline luoma=z2/luoma
fi

if has shallow; then
  # equal sequencing budget: the same cells at a fraction p of the reads (binomial thinning of every count);
  # z2s/share holds the mean share of the reads of every gene in control cells (NAME.ctrl.tsv)
  mkdir -p z2s/share "$OUT"/shallow
  [ -f z2s/share/K562_CRISPRa.ctrl.tsv ] || $NICE $BIN ingest data/NormanWeissman2019_filtered.h5ad plain "" "" 0 $U z2s/share/K562_CRISPRa
  [ -f z2s/share/drug_MCF7.ctrl.tsv ] || $NICE $BIN ingest data/SrivatsanTrapnell2020_sciplex3.h5ad drug cell_line "" 0 $U z2s/share/drug
  [ -f z2s/share/KOLF_strong.ctrl.tsv ] || env XKEY=layers/counts PCOL=gene_target CTL=NTC $NICE $BIN stream data/KOLF_strong.h5ad "" channel $U z2s/share/KOLF_strong
  for p in 0.05 0.1 0.2 0.3 0.5; do mkdir -p z2s/$p
    [ -f z2s/$p/K562_CRISPRa.z.f32 ] || env THIN=$p $NICE $BIN ingest data/NormanWeissman2019_filtered.h5ad plain "" "" 0 $U z2s/$p/K562_CRISPRa
    [ -f z2s/$p/drug_MCF7.z.f32 ] || env THIN=$p $NICE $BIN ingest data/SrivatsanTrapnell2020_sciplex3.h5ad drug cell_line "" 0 $U z2s/$p/drug
  done
  for p in 0.05 0.1 0.2 0.3 0.5; do mkdir -p z2s/$p
    [ -f z2s/$p/KOLF_strong.z.f32 ] || env XKEY=layers/counts PCOL=gene_target CTL=NTC THIN=$p $NICE $BIN stream data/KOLF_strong.h5ad "" channel $U z2s/$p/KOLF_strong
  done
  need_k
  if ! stepdone shallow; then
    L=""; for s in $COSTSCREENS; do L="$L $s=z2/$s"; done
    prun shallow $L; markdone shallow
  fi
fi

if has cost; then
  # read-aware panels: greedy gain per read, the read share of a gene taken from the control cells of the screen
  need_k
  mkdir -p "$OUT"/panels_cost
  CS=""; for s in $COSTSCREENS; do CS="$CS $s=z2/$s"; done
  prun panel_cost $CS
  stepdone design_cost || { prun design_cost $CS; markdone design_cost; }
fi

if has downstream; then
  # complexes (CORUM), gene set enrichment (Hallmark, GO biological process), regulators and patient pathways on the
  # predicted profiles, each against the same analysis on the held-out replicate; gene set libraries from Enrichr
  need_k
  mkdir -p genesets "$OUT"/dump "$OUT"/dump_tab
  for L in CORUM MSigDB_Hallmark_2020 GO_Biological_Process_2023; do
    [ -s genesets/$L.gmt ] || cp "$SRC"/../../source_data/pilot_design/genesets/$L.gmt genesets/ 2>/dev/null || curl -sf -o genesets/$L.gmt "https://maayanlab.cloud/Enrichr/geneSetLibrary?mode=text&libraryName=$L"
  done
  prun dump $SCREENS feline=z2/feline luoma=z2/luoma
  if ! stepdone downstream; then
    N=""; for s in $SCREENS feline=z2/feline luoma=z2/luoma; do N="$N ${s%%=*}"; done
    $NICE $BIN downstream "$OUT"/dump genesets "$OUT"/downstream $N > logs/downstream.log 2>&1
    markdone downstream
  fi
fi

if has extend; then
  # further test datasets: panels and the design with every comparator
  need_k
  prun panel $EXTSCREENS
  stepdone design_ext || { prun design_ext $EXTSCREENS; markdone design_ext; }
fi

if has findings; then
  # pre-specified published findings on the predicted profiles, ten splits; downstream analyses of the further datasets
  need_k
  mkdir -p genesets "$OUT"/dumpF "$OUT"/dumpF_tab
  prun dumpf $FINDSCREENS
  if ! stepdone findings; then
    $NICE $BIN findings "${FINDSPEC:-$SRC/../../source_data/pilot_design/findings/findings.tsv}" genesets "$OUT"/dumpF "$OUT"/findings > logs/findings.log 2>&1
    N=""; for s in $EXTSCREENS; do N="$N ${s%%=*}"; done
    $NICE $BIN downstream "$OUT"/dumpF genesets "$OUT"/downstream_ext $N > logs/downstream_ext.log 2>&1
    markdone findings
  fi
fi

if has report; then
  # copy the read shares and cohort tables next to the results, so that $OUT alone is enough for the report
  mkdir -p "$OUT"/share "$OUT"/cohorts
  for s in $COSTSCREENS; do for e in ctrl.tsv meta.tsv; do
    if [ -f z2s/share/$s.$e ]; then cp z2s/share/$s.$e "$OUT"/share/; fi
  done; done
  for p in feline luoma; do if [ -f z2/$p.meta.tsv ]; then cp z2/$p.meta.tsv "$OUT"/cohorts/; fi; done
  PYTHON=$PY bash "$SRC"/pipeline/report.sh "$OUT" "$OUT"/cohorts "${REPORT:-report}"
fi
echo REPRODUCE_DONE
