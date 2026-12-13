#define main pair_main
#include "pair.c"
#undef main
int main(int ac,char**av){
 double secs=ac>1?atof(av[1]):30;if(ac>2)rs=strtoull(av[2],0,10);
 load();double start=now(),end=start+secs;memcpy(a,besta,N);E=energy();save();
 descend();pairdescent();check();
 for(int round=0;round<100&&now()<end;round++){
  int bd=0,bp=-1,bq=-1,br=-1;long tested=0;
  for(int p=0;p<N-2;p++){
   int dp=delta(p);flip(p);
   for(int q=p+1;q<N-1;q++){
    int dq=delta(q);flip(q);
    for(int r=q+1;r<N;r++){int d=dp+dq+delta(r);tested++;if(d<bd){bd=d;bp=p;bq=q;br=r;}}
    flip(q);
   }
   flip(p);
   if((p&15)==0&&now()>end)break;
  }
  fprintf(stderr,"round %d tested %ld bestdelta %d triple %d %d %d E %ld elapsed %.2f\n",round,tested,bd,bp,bq,br,E,now()-start);fflush(stderr);
  if(bp<0)break;
  int d=delta(bp);flip(bp);E+=d;d=delta(bq);flip(bq);E+=d;d=delta(br);flip(br);E+=d;
  descend();pairdescent();check();save();
 }
 fprintf(stderr,"DONE %ld\n",E);return 0;
}
