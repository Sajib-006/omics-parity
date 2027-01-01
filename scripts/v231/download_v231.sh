#!/usr/bin/env bash
# v231 downloads, run on ARC in tmux from the project root. Finished files are skipped. usage: download_v231.sh geo|pbta|gdc
set -u
R=data/raw/v231; mkdir -p $R logs; UA=generic-client
G=https://ftp.ncbi.nlm.nih.gov/geo/series
get() { # url outfile
  [ -f "$2.done" ] && { echo "skip $2"; return; }
  mkdir -p "$(dirname "$2")"
  for t in 1 2 3 4 5 6; do curl -sSL --fail -A $UA -C - -o "$2" "$1" && { sha256sum "$2" | cut -d' ' -f1 > "$2.done"; echo "ok $2 $(stat -c %s "$2")"; return; }; sleep $((t*15)); done
  echo "FAILED $1"
}
geo() { # series kind file
  get "$G/${1%???}nnn/$1/$2/$3" "$R/geo/$3"; }
case $1 in
geo)
  geo GSE183653 suppl GSE183653_meningioma_tpm.csv.gz
  geo GSE183647 suppl GSE183647_meningioma_betas.csv.gz
  geo GSE189672 suppl GSE189672_RNAseq_raw_counts.csv.gz
  geo GSE189672 suppl GSE189672_Clinical_data.xlsx
  geo GSE189521 suppl GSE189521_Methylation_sample_sheet.csv.gz
  geo GSE189521 matrix GSE189521_series_matrix.txt.gz
  geo GSE73517 matrix GSE73517_series_matrix.txt.gz
  geo GSE73515 matrix GSE73515_series_matrix.txt.gz
  geo GSE66863 matrix GSE66863_series_matrix.txt.gz
  geo GSE66836 matrix GSE66836_series_matrix.txt.gz
  geo GSE60645 matrix GSE60645-GPL10558_series_matrix.txt.gz
  geo GSE60645 matrix GSE60645-GPL13534_series_matrix.txt.gz
  geo GSE85217 suppl GSE85217_M_exp_763_MB_SubtypeStudy_TaylorLab.txt.gz
  geo GSE85212 suppl GSE85212_Methylation_763samples_SubtypeStudy_TaylorLab_beta_values.txt.gz
  geo GSE85212 matrix GSE85212_series_matrix.txt.gz
  geo GSE85217 matrix GSE85217_series_matrix.txt.gz
  geo GSE68339 matrix GSE68339-GPL10558_series_matrix.txt.gz
  geo GSE68339 matrix GSE68339-GPL13534_series_matrix.txt.gz
  geo GSE263083 suppl GSE263083_read_counts.txt.gz
  geo GSE263083 suppl GSE263083_gene_tpm.txt.gz
  geo GSE263083 matrix GSE263083_series_matrix.txt.gz
  geo GSE263434 suppl GSE263434_Matrix_processed_normalized_beta_values.txt.gz
  geo GSE263434 matrix GSE263434_series_matrix.txt.gz ;;
pbta)
  B=https://s3.amazonaws.com/d3b-openaccess-us-east-1-prd-pbta/open-targets/v15
  for f in md5sum.txt methyl-md5sum.txt histologies.tsv gene-expression-rsem-tpm-collapsed.rds methyl-beta-values.rds; do get $B/$f $R/pbta/$f; done
  (cd $R/pbta && grep -hE " (\./)?(histologies.tsv|gene-expression-rsem-tpm-collapsed.rds|methyl-beta-values.rds)$" md5sum.txt methyl-md5sum.txt | sort -u | md5sum -c -) ;;
gdc)
  one() { # cohort omic id md5 name   (GDC's public Amazon mirror first, then the GDC API; md5 from the manifest is always checked)
    case $1 in target_*) b=gdc-target-phs000218-2-open;; htmcp_*) b=gdc-cgci-phs000235-2-open;; cptac_*) b=gdc-cptac-phs001287-2-open;; esac
    f=data/raw/v231/gdc/$1/$2/$3; [ -f $f.ok ] && return; mkdir -p $(dirname $f)
    for t in 1 2 3 4 5; do u=https://$b.s3.amazonaws.com/$3/$5; [ $t -gt 2 ] && u=https://api.gdc.cancer.gov/data/$3; curl -sSL --fail -A generic-client -o $f $u && [ "$(md5sum < $f | cut -d' ' -f1)" = "$4" ] && { touch $f.ok; return; }; sleep $((t*10)); done; echo "FAILED $1 $2 $3"; }
  export -f one
  tail -n +2 docs/v231/gdc_manifest.tsv | tr -d '\r' | awk -F'\t' '{print $1,$2,$6,$8,$7}' | xargs -P 6 -L 1 bash -c 'one "$@"' _
  echo "gdc files ok: $(find $R/gdc -name '*.ok' | wc -l) of $(($(wc -l < docs/v231/gdc_manifest.tsv)-1))" ;;
esac
echo "END $1 $(date)"
