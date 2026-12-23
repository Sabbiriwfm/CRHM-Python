from crhm_verify import *
def test():
    # Compile the actual archived C++ helper with a minimal framework shim.
    here=Path(__file__).resolve().parent
    with tempfile.TemporaryDirectory() as td:
        p=Path(td)
        for name in ('ClassMuskingum.cpp','ClassMuskingum.h'): shutil.copy2(here/name,p/name)
        (p/'ClassModule.h').write_text("""#include <algorithm>
#include <stdexcept>
#include <cstddef>
using std::max;
struct Global { static double Interval; static long Freq; };
enum class TExcept { TERMINATE };
struct CRHMException: std::runtime_error { CRHMException(const char* s,TExcept):std::runtime_error(s){} };
inline void LogError(const CRHMException&) {}
""")
        (p/'main.cpp').write_text("""#include <iostream>
#include <iomanip>
#include "ClassMuskingum.h"
double Global::Interval; long Global::Freq;
int main(){double k,x,lag,in,out=0; int n; std::cin>>Global::Freq>>k>>x>>lag>>n; Global::Interval=1.0/Global::Freq; ClassMuskingum r(&in,&out,&k,&x,&lag,1); std::cout<<std::setprecision(17); while(n--){std::cin>>in;r.DoMuskingum();std::cout<<out<<" "<<r.Left(0)<<std::endl;}}
""".replace('\\n','\n'))
        subprocess.run(['g++','-std=c++11',str(p/'main.cpp'),str(p/'ClassMuskingum.cpp'),'-o',str(p/'ref')],check=True)
        rng=np.random.default_rng(90); worst=0; count=0
        for freq in (1,4,24):
            for lag in (0,6,24,48):
                for x in (0,.1,.25):
                    k=1/freq; q=rng.uniform(0,10,100); r=Muskingum(k,x,lag,freq)
                    data=f'{freq} {k} {x} {lag} {len(q)}\n'+' '.join(map(str,q))
                    ref=np.array([[float(v) for v in l.split()] for l in subprocess.check_output([str(p/'ref')],input=data,text=True).splitlines()]); actual=np.array([[r.step([v])[0],r.left()[0]] for v in q]); np.testing.assert_allclose(actual,ref,atol=1e-11,rtol=1e-12); np.testing.assert_allclose(np.cumsum(q)-np.cumsum(actual[:,0]),actual[:,1],atol=1e-10); worst=max(worst,float(abs(actual-ref).max())); count+=len(q)
        print(f'Archived C++ fixed-lag helper: {count} intervals PASS; max error {worst:.3g}')
        a=p/'a.txt'; b=p/'b.txt'; a.write_text('time x\nunits (mm)\n2025-01-01T01:00 1\n'); b.write_text(a.read_text()); assert compare(a,b)['pass'].all(); b.write_text(a.read_text().replace(' 1\n',' 2\n')); assert not compare(a,b)['pass'].all(); print('Comparator positive and negative tests PASS')
if __name__=='__main__': test()
