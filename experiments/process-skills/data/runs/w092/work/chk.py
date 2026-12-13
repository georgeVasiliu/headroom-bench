import numpy as np,sys,random
sys.argv=['x','12','6','5','r','/work/s12.txt']
exec(open('gen.py').read().replace("if __name__=='__main__':","if False:"))
L0=build_random(12,random.Random(5))
b,bl,it=search(L0,6,5,'/work/s12.txt')
print('reported',b,'fresh',count_all(bl,np.arange(12)))
