"""Run the public, derived-data replication. No WVS respondent data required."""
import os,sys,subprocess,shutil
from pathlib import Path
ROOT=Path(__file__).resolve().parent
os.environ.setdefault('MPLBACKEND','Agg')
os.environ.setdefault('MPLCONFIGDIR',str(Path(os.environ.get('TMPDIR','/tmp'))/'trust_replication_matplotlib'))
full='--permutations' in sys.argv
steps=['statistics.py','figure2.py','figure3.py','figure4.py','figure5.py','figures_D.py','figureE1.py','appendix_G_radius.py']
if full:steps+=['appendix_F_permutation.py','appendix_C_mgm.py','validate_tables.py']
for script in steps:
 print(f'Running {script}',flush=True)
 subprocess.run([sys.executable,str(ROOT/'code'/script)],check=True,cwd=ROOT)
for name in ['Table1','TableA1']:
 shutil.copy2(ROOT/f'reference/tables/{name}.csv',ROOT/f'outputs/tables/{name}.csv')
shutil.copy2(ROOT/'reference/figures/Figure1.pdf',ROOT/'outputs/figures/Figure1.pdf')
shutil.copy2(ROOT/'reference/figures/Figure1.eps',ROOT/'outputs/figures/Figure1.eps')
print('Completed. Figure1 is the supplied illustrative source asset. See outputs/validation for mismatches.')
