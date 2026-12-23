import argparse
from crhm_release import prepare_native, run_inputs
p=argparse.ArgumentParser(description='Run trusted CRHM projects using native backend')
p.add_argument('project'); p.add_argument('observations',nargs='+'); p.add_argument('--exe'); p.add_argument('--output',default='runs'); p.add_argument('--build-dir',default='crhm_build'); p.add_argument('--single-map',action='store_true'); p.add_argument('--extra',action='append',default=[])
if __name__=='__main__':
    from crhm_runner import inspect_project
    a=p.parse_args(); refs=inspect_project(a.project)['observations']; mapping={}
    if a.single_map:
        if len(refs)!=1 or len(a.observations)!=1: p.error('--single-map requires exactly one reference and observation')
        mapping={refs[0]:a.observations[0]}
    print(run_inputs(a.project,a.observations,a.exe or prepare_native(a.build_dir),a.output,mapping=mapping,extra_files=a.extra))
