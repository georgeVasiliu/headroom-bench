#define main pair_main
#include "pair.c"
#undef main
int main(int ac,char**av){
 double secs=ac>1?atof(av[1]):30;if(ac>2)rs=strtoull(av[2],0,10);
 load();double start=now(),end=start+secs;memcpy(a,besta,N);E=energy();save();
 descend();pairdescent();check();
 for(int round=0;round<100&&now()<end;round++){
  int bd=0,bp=-1,bq=-1,br=-1,bs=-1,abort=0;long tested=0;
  for(int p=0;p<N-3&&!abort;p++){
   int dp=delta(p);flip(p);
   for(int q=p+1;q<N-2;q++){
    int dq=delta(q);flip(q);
    for(int r=q+1;r<N-1;r++){
     int dr=delta(r);flip(r);
     for(int s=r+1;s<N;s++){int d=dp+dq+dr+delta(s);tested++;if(d<bd){bd=d;bp=p;bq=q;br=r;bs=s;}}
     flip(r);
    }
    flip(q);
   }
   flip(p);
   if(now()>end)abort=1;
  }
  fprintf(stderr,"round %d tested %ld bestdelta %d move %d %d %d %d E %ld elapsed %.2f\n",round,tested,bd,bp,bq,br,bs,E,now()-start);fflush(stderr);
  if(bp<0)break;
  int d=delta(bp);flip(bp);E+=d;d=delta(bq);flip(bq);E+=d;d=delta(br);flip(br);E+=d;d=delta(bs);flip(bs);E+=d;
  descend();pairdescent();check();save();
 }
 fprintf(stderr,"DONE %ld\n",E);return 0;
}
