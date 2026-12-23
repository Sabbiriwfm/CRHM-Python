from crhm_app import *
import tempfile

def test():
    with tempfile.TemporaryDirectory() as td:
        p=Path(td); (p/'output.txt').write_text('time\tSWE(1)\tSd(1)\nunits\t(mm)\t(mm)\n2025-01-01T01:00\t1\t2\n2025-01-01T02:00\t3\t4\n')
        df,stats=export_results(p); assert len(df)==2 and stats.loc['SWE(1)','mean']==2
        assert (p/'results.xlsx').exists() and len(list((p/'plots').glob('*.png')))==2
        (p/'output.txt').write_text('time\tx\nunits\t(mm)\n2025-01-01T01:00\t1\t2\n')
        try: read_output(p/'output.txt')
        except ValueError: pass
        else: raise AssertionError('Malformed row accepted')
    print('Output parsing, statistics, Excel, plots, malformed-row rejection PASS')
if __name__=='__main__': test()
