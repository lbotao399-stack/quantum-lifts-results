"""Build a second copy of the kernel that accepts a contiguous row range."""
from pathlib import Path
def code():
 s=Path(__file__).with_name('topo.cpp').read_text()
 for old,new in [
     ('assert(argc==3);int wanted=atoi(argv[2]);assert(0<=wanted&&wanted<=cols);',
      'assert(argc==4);int start=atoi(argv[2]),wanted=atoi(argv[3]);assert(0<=start&&0<wanted&&start+wanted<=cols);'
      'int base=start/(W*Q),skip=start%(W*Q);'),
     ('int stop=(wanted+W*Q-1)/(W*Q);','int stop=(skip+wanted+W*Q-1)/(W*Q);'),
     ('evaluate(g,t);','evaluate(g,t+base);'),
     ('path+".values"','"suffix-"+to_string(start)+".values"'),
     ('((i/Q)/W*Q+i%Q)*W+(i/Q)%W','(((i+skip)/Q)/W*Q+(i+skip)%Q)*W+((i+skip)/Q)%W')]:
     assert s.count(old)==1
     s=s.replace(old,new)
 return s
if __name__=='__main__':Path('suffix.cpp').write_text(code())
