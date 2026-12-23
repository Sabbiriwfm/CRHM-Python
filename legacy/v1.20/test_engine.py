from pathlib import Path
import tempfile
from crhm_engine import *
def test():
 with tempfile.TemporaryDirectory() as d:
  p=Path(d)/'test.prj'; o=Path(d)/'test.obs'
  sections={'Dimensions':['nhru 2','nlay 1','nobs 1'],'Macros':[],'Observations':['test.obs'],'Dates':['2025 1 1','2025 1 2'],'Modules':[m+' Python' for m in MODULES],'Parameters':sum(([f'Shared {k}',v] for k,v in {'hru_area':'1 2','py_capacity':'5','py_initial_soil':'0','py_initial_swe':'0','py_degree_day':'3','py_drain_per_hour':'.1','py_station':'1','py_destination':'2 0'}.items()),[])}
  p.write_text('Synthetic fixture\n'+''.join(k+':\n######\n'+'\n'.join(v)+'\n######\n' for k,v in sections.items()))
  o.write_text('Synthetic\nt 1 (C)\np 1 (mm/int)\n######\n'+''.join(f'2025 1 1 {h} 0 {(-5 if h<12 else 5)} 1\n' for h in range(1,25)))
  result=run_python(p,o,Path(d)/'out.csv'); assert len(result)==24; assert result.water_error_m3.abs().max()<1e-8; assert result.discharge_m3_s.max()>0
  p.write_text(p.read_text().replace('PySnow','SnobalCRHM#2'))
  try: run_python(p,o,Path(d)/'out.csv')
  except NotImplementedError: pass
  else: raise AssertionError('Unsupported module accepted')
  print('24-hour synthetic water balance and unsupported-module rejection PASS')
if __name__=='__main__': test()
