"""Forced orientation signs for the native divided jets, with a complete labelled check."""
from itertools import combinations
def sigma(s):
    return (-1)**(s*(s-1)//2+s+1)

def native_sign(S,A):
    B=tuple(i for i in S if i not in A)
    k=len(S)+(len(A)+1)*len(B)+sum(i>j for i in A for j in B)
    return (-1)**k

def check():
    splits=changed=0
    for s in range(1,5):
        for word in combinations(range(4),s):
            for a in range(1,s):
                for u in combinations(word,a):
                    b=tuple(i for i in word if i not in u)
                    eps=(-1)**sum(i>j for i in u for j in b)
                    cell=(-1)**(a-1)*eps
                    n=native_sign(word,u)
                    assert cell*sigma(len(u))*sigma(len(b))==sigma(s)*n
                    splits+=1
                    if 3 in word:
                        # Replace the last exterior label by a dotted derivative with an odd parameter.
                        # The two dotted choices have the same shuffle sign.
                        raw=native_sign(word[:-1],tuple(i for i in u if i!=3))
                        move=(-1)**(len(u)+1) if 3 in b else 1
                        assert move*n==-raw
                        changed+=2
    assert sigma(1)==sigma(2)==1 and sigma(3)==sigma(4)==-1
    return dict(splits=splits,odd_substitutions=changed,orientation=[sigma(t) for t in range(1,5)])
if __name__=='__main__':print(check())
