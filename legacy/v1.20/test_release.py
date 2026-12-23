from crhm_release import *
import tempfile

def test():
    with tempfile.TemporaryDirectory() as td:
        p=Path(td)
        for n in ('ClassClark.cpp','ClassClark.h'): shutil.copy2(Path(__file__).parent/n,p/n)
        (p/'ClassModule.h').write_text('#include <algorithm>\nusing std::max;\nstruct Global { static double Interval; static long Freq; };\n')
        (p/'main.cpp').write_text('''#include <iostream>
#include <iomanip>
#include "ClassClark.h"
double Global::Interval; long Global::Freq;
int main(){double k,l,in,out=0; int n; std::cin>>Global::Freq>>k>>l>>n; Global::Interval=1.0/Global::Freq; ClassClark r(&in,&out,&k,&l,1); std::cout<<std::setprecision(17); while(n--){std::cin>>in;r.DoClark();std::cout<<out<<" "<<r.Left(0)<<std::endl;}}
''')
        subprocess.run(['g++','-std=c++11',str(p/'main.cpp'),str(p/'ClassClark.cpp'),'-o',str(p/'ref')],check=True)
        rng=np.random.default_rng(115); worst=0; count=0
        for f in (1,4,24):
            for lag in (0,6,24,48):
                for k in (1/f,2/f,5/f):
                    q=rng.uniform(0,10,100); r=Clark(k,lag,f)
                    ref=np.array([[float(v) for v in l.split()] for l in subprocess.check_output([str(p/'ref')],input=f'{f} {k} {lag} 100\n'+' '.join(map(str,q)),text=True).splitlines()])
                    a=np.array([[r.step([v])[0],r.left()[0]] for v in q]); np.testing.assert_allclose(a,ref,atol=1e-11,rtol=1e-12); np.testing.assert_allclose(np.cumsum(q)-np.cumsum(a[:,0]),a[:,1],atol=1e-10); worst=max(worst,float(abs(a-ref).max())); count+=len(q)
        print(f'Clark: {count} intervals PASS; max error {worst:.3g}')
if __name__=='__main__': test()
