import re
s=open('lns.c').read()
s=s.replace('    if(nslots<oldn){','    if(iters<5) fprintf(stderr,"iter %lld: win %d,%d rad %d nrem %d oldn %d rbest %d rnodes %d nslots %d\\n",iters,tx,ty,rad,nrem,oldn,rbest,rnodes,nslots);\n    if(nslots<oldn){')
open('lns2.c','w').write(s)
