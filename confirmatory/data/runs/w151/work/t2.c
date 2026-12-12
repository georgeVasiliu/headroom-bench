#define main oldmain
#include "ls.c"
#undef main
int main(void){
  init_dihedral(); buildW();
  for(int r=0;r<N;r++){
    setcolmask(r); for(int c=0;c<N;c++) posn[L[r][c]]=c;
    int feas=0,maxd=-99; long f0=0; for(int q=0;q<N;q++) if(q!=r) f0+=paircount(r,q);
    for(int c1=0;c1<N;c1++) for(int c2=c1+1;c2<N;c2++){
      int a=L[r][c1],b=L[r][c2];
      if((colmask[c2]>>a)&1) continue; if((colmask[c1]>>b)&1) continue;
      feas++;
      int d = wget(c1,c2,a,b) - wget(c2,c1,a,b);
      for(int x=0;x<N;x++){ if(x==a||x==b) continue; int px=posn[x];
        d += wget(px,c2,a,x) - wget(px,c1,a,x);
        d += wget(px,c1,b,x) - wget(px,c2,b,x); }
      if(d>maxd)maxd=d;
    }
    printf("r=%2d feas=%3d maxdelta=%d f=%ld\n",r,feas,maxd,f0);
  }
  return 0;
}
