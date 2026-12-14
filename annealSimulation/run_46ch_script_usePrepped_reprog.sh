#!/usr/bin/env bash
set -euo pipefail

if [ "$#" -ne 23 ] && [ "$#" -ne 25 ]; then
  echo "Usage: $0 <outDir> <inSuffix> <setId> <epsblob> <epsij_scale> <surfself> <sigdeli> <sigdelf> <sigactdeli> [<dsigactdel>] <sigactdelf> <Temi> <Temf> <lmni> <lmnf> <surfDiffu> <sgactau> <actscalei> [<dactscale>] <actscalef> <pref> <start> <start_anneal> <simlength> <Tp>" >&2
  exit 1
fi

out_dir="$1"
in_suffix="$2"
set_id="$3"
epsblob="$4"
epsij_scale="$5"
surfself="$6"
sigdeli="$7"
sigdelf="$8"
sigactdeli="$9"
if [ "$#" -eq 25 ]; then
  dsigactdel="${10}"
  sigactdelf="${11}"
  Temi="${12}"
  Temf="${13}"
  lmni="${14}"
  lmnf="${15}"
  surf_diffu="${16}"
  sgactau="${17}"
  actscalei="${18}"
  dactscale="${19}"
  actscalef="${20}"
  pref="${21}"
  start="${22}"
  start_anneal="${23}"
  simlength="${24}"
  Tp="${25}"
else
  dsigactdel=""
  sigactdelf="${10}"
  Temi="${11}"
  Temf="${12}"
  lmni="${13}"
  lmnf="${14}"
  surf_diffu="${15}"
  sgactau="${16}"
  actscalei="${17}"
  dactscale=""
  actscalef="${18}"
  pref="${19}"
  start="${20}"
  start_anneal="${21}"
  simlength="${22}"
  Tp="${23}"
fi

calc() {
  echo "scale=6; $*" | bc
}

if [ -z "$dsigactdel" ]; then
  dsigactdel="$(calc "$sigactdelf - $sigactdeli")"
fi
if [ -z "$dactscale" ]; then
  dactscale="$(calc "$actscalef - $actscalei")"
fi

# Derived simulation scales used in the parameter file.
kspring="$(calc "$epsblob / 8")"
epshertz="$(calc "$epsblob * 4.0")"
surftauinv="$(calc "$surfself * 1.0")"
surfcross="$(calc "$surfself * 0.125")"
lmn_scalei="$(calc "$epsij_scale * $lmni")"
lmn_scalef="$(calc "$epsij_scale * $lmnf")"
seed_value="$(calc "$set_id * 1000 + $actscalei * 100 + $sigactdeli * 100 + 5 * $sgactau")"
# FileInput.h parses the seed with atoi; make that effective integer explicit.
seed="${CHROM_MD_SEED_OVERRIDE:-${seed_value%%.*}}"
if ! [[ "$seed" =~ ^[0-9]+$ ]]; then
  echo "Error: CHROM_MD_SEED_OVERRIDE must be a non-negative integer (got '$seed')." >&2
  exit 1
fi

# Select ellipsoid axes from geometry mode.
case "$pref" in
  ell)
    ea=9
    eb=6
    ec=2.5
    ;;
  sph)
    ea=5.5
    eb=5.5
    ec=5.5
    ;;
  *)
    echo "Error: pref must be 'ell' or 'sph' (got '$pref')." >&2
    exit 1
    ;;
esac

run_root="${CHROM_RUN_ROOT:-.}"
starts_root="${CHROM_STARTS_ROOT:-$run_root}"
surface_root="${CHROM_SURFACE_ROOT:-$run_root}"
dewin="${CHROM_DEWIN:-5000}"
passive_init_steps="${CHROM_PASSIVE_INIT_STEPS:-20000}"
thermo_interval="${CHROM_THERMO:-50}"
dump_interval="${CHROM_DUMP:-1000}"
if ! [[ "$passive_init_steps" =~ ^[0-9]+$ ]]; then
  echo "Error: CHROM_PASSIVE_INIT_STEPS must be a non-negative integer (got '$passive_init_steps')." >&2
  exit 1
fi
if ! [[ "$thermo_interval" =~ ^[1-9][0-9]*$ ]]; then
  echo "Error: CHROM_THERMO must be a positive integer (got '$thermo_interval')." >&2
  exit 1
fi
if ! [[ "$dump_interval" =~ ^[1-9][0-9]*$ ]]; then
  echo "Error: CHROM_DUMP must be a positive integer (got '$dump_interval')." >&2
  exit 1
fi
set_dir_name="Set_${set_id}_in${in_suffix}_${pref}_Tp${Tp}"
main_dir="$run_root/$set_dir_name"
surface_main_dir="$surface_root/$set_dir_name"
start_set_dir="$starts_root/$set_dir_name"
shared_starts_dir="$starts_root/${in_suffix}_${pref}_Tp${Tp}_starts"
surfcyc=1000
if [ "$Tp" = "0" ]; then
  set_dir_name="Set_${set_id}_in${in_suffix}_${pref}"
  main_dir="$run_root/$set_dir_name"
  surface_main_dir="$surface_root/$set_dir_name"
  start_set_dir="$starts_root/$set_dir_name"
  shared_starts_dir="$starts_root/${in_suffix}_${pref}_starts"
  surfcyc=500
fi

starts_dir="$start_set_dir"
if [ ! -f "$starts_dir/testWhole_46c-SimStart_${in_suffix}_${set_id}.dat" ]; then
  starts_dir="$shared_starts_dir"
fi

mkdir -p "$main_dir/$out_dir"
par_file="$main_dir/$out_dir/Para_test_46c_whole_${set_id}.par"

cat > "$par_file" <<PAR
Nchrom            46
nPatchTot         1058
Temi              ${Temi}
Temf              ${Temf}
dt                0.001
gamma             10
rotgamma          100
chromAct          0
actscalei         ${actscalei}
dactscale         ${dactscale}
actscalef         ${actscalef}
rho               0.1
pressure          0
init_read         ${start}
startGeom         0
seed              ${seed}
Label             Conf
TSfact            2
eqRun             ${start_anneal}
totRun            ${simlength}
thermo            ${thermo_interval}
dump              ${dump_interval}
ellai             ${ea}
ellbi             ${eb}
ellci             ${ec}
ellaf             9
ellcf             2.5
dellwin           ${dewin}
eps_blob          ${epsblob}
springscale       ${kspring}
espij_scale       ${epsij_scale}
eps_hertz         ${epshertz}
nSurfBasicPoints  2500
surfNeighfact     1.75
nSurfCycPoints    ${surfcyc}
refineRounds      5
delta_Ar_th       0.1
surfPhi           0.35
surfSelf          ${surfself}
surfCrossi        ${surfcross}
surfCrossf        ${surfcross}
surfDiffu         ${surf_diffu}
lamin_scalei      ${lmn_scalei}
lamin_scalef      ${lmn_scalef}
taup              100
sigdeli           ${sigdeli}
sigdelf           ${sigdelf}
nGrid             1000
tau_theta         ${sgactau}
sigactdeli        ${sigactdeli}
dsigactdel        ${dsigactdel}
sigactdelf        ${sigactdelf}
surftauinv        ${surftauinv}
surfrestore       1.0
hic_cut           0.5
hic_decay         0.25
passiveInitSteps  ${passive_init_steps}
PAR

surf_dir="prepSurf_perturb"
cp "$surface_main_dir/$surf_dir/Conf-finalfixedSurfFile_ea${ea}_eb${eb}_ec${ec}_5.dat" "$main_dir/$out_dir/"
cp "$surface_main_dir/$surf_dir/Conf-SurfCyc_ea${ea}_eb${eb}_ec${ec}_5.dat" "$main_dir/$out_dir/"

md_binary="${CHROM_MD_BINARY:-mdChrom_batch_gr.exe}"
if [[ "$md_binary" != */* ]]; then
  md_binary="./$md_binary"
fi
"$md_binary" \
  "$par_file" \
  "$starts_dir/testWhole_46c-SimStart_${in_suffix}_${set_id}.dat" \
  "$starts_dir/testWhole_46c-IntMat_${in_suffix}_${set_id}.dat" \
  "$main_dir/$out_dir/"
