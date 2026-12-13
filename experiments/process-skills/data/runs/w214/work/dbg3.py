s=open('sa.c').read()
s=s.replace('if((it&1023)==0){','if(1){ build_inv(); {int sv=total; recompute_all(); if(sv!=total) printf("BAD it=%ld type=%d sv=%d fresh=%d\\n",it,type,sv,total);} ')
open('sa4.c','w').write(s)
