def ok1d(A):
    A=set(A); L=max(A)+1
    for a in A:
        for k in range(1,L):
            for pat in ((a+k,a+3*k),(a+2*k,a+3*k)):
                if all(x in A for x in pat): return False
            for pat in ((a-k,a-3*k),(a-k,a-2*k)):
                if all(x in A for x in pat): return False
    return True
A45=[0,1,2,5,8,9,10,16,18,21,33,37,40,41,42]
print(ok1d(A45))
def count(f,g,A,B):
    n=0
    for x in range(23):
        for y in range(23):
            if f(x,y) in A and g(x,y) in B: n+=1
    return n
# f=x+y,g=x-y+22
print(count(lambda x,y:x+y, lambda x,y:x-y+22, set(A45), set(A45)))
