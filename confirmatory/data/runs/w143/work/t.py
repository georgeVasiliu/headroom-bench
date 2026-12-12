from lib import *
def D20():
    # idx: k -> r^k (0..9), 10+k -> r^k s
    def mul(a,b):
        ta,ka=divmod(a,10); tb,kb=divmod(b,10)
        if ta==0 and tb==0: return (ka+kb)%10
        if ta==0 and tb==1: return 10+(ka+kb)%10
        if ta==1 and tb==0: return 10+(ka-kb)%10
        return (ka-kb)%10
    return [[mul(i,j) for j in range(20)] for i in range(20)]
L=D20()
print(check_latin(L))
print(count(L))
