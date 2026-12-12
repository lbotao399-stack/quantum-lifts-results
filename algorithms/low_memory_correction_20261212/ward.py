"""Exact intertwining checks on the finite letter ranges of the correction problem."""
from records import *
def generator(word,i,j):
 for m,(a,b,s) in enumerate(word):
  if i=='spin':
   if j==1 and b:c,t=a+1,(a+1,b-1,s)
   elif j==-1 and a:c,t=b+1,(a-1,b+1,s)
   else:continue
  else:
   if i in s or j not in s:continue
   c=(-1)**sum(min(i,j)<v<max(i,j) for v in s)
   t=a,b,tuple(sorted(i if v==j else v for v in s))
  yield c,word[:m]+(t,)+word[m+1:]
def action(word):
 if len(word)==1:return {(a,b):c for c,a,b in Q_letter(word[0])}
 return tq.species_rules(word,len(word)-1)
def run():
 letters=letters_up_to(4,4)
 generators=[(0,1),(1,0),(1,2),(2,1),('spin',1),('spin',-1)]
 counts=[]
 for n,d in ((1,4),(2,2),(3,0)):
  count=0
  for word in itertools.product([l for l in letters if sum(l[:2])<=d],repeat=n):
   if sum(sum(l[:2]) for l in word)>d:continue
   out=action(word)
   for root in generators:
    dif=defaultdict(Fraction)
    for w,c in out.items():
     for h,t in generator(w,*root):dif[t]+=h*c
    for h,t in generator(word,*root):
     for w,c in action(t).items():dif[w]-=h*c
    assert not any(dif.values()),(word,root,{k:v for k,v in dif.items() if v})
    count+=1
  counts.append(count)
 source=original()
 for root in ((0,1),(1,2),('spin',1)):
  assert not ta.projection.action(source,*root)
 print(json.dumps(dict(ward_equations=counts,highest_checks=3,terms=len(source))))
if __name__=='__main__':run()
