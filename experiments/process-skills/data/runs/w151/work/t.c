#define main oldmain
#include "ls.c"
#undef main
int main(void){
  init_dihedral();
  buildW();
  long tot=totalcount();
  long s=0; for(int r=0;r<N;r++) s+=rowobj(r);
  printf("total=%ld  sum_rowobj/2=%ld\n",tot,s/2);
  /* check row objectives individually */
  for(int r=0;r<N;r++){
    long f=0; for(int q=0;q<N;q++) if(q!=r) f+=paircount(r,q);
    printf("r=%d rowobj=%ld f=%ld\n",r,rowobj(r),f);
  }
  /* test delta of a random feasible swap */
  int r=0; setcolmask(r); for(int c=0;c<N;c++) posn[L[r][c]]=c;
  int cnt=0;
  for(int c1=0;c1<N&&cnt<6;c1++) for(int c2=c1+1;c2<N&&cnt<6;c2++){
    int a=L[r][c1],b=L[r][c2];
    if((colmask[c2]>>a)&1) continue;
    if((colmask[c1]>>b)&1) continue;
    int d = wget(c1,c2,a,b) - wget(c2,c1,a,b);
    for(int x=0;x<N;x++){ if(x==a||x==b) continue; int px=posn[x];
      d += wget(px,c2,a,x) - wget(px,c1,a,x);
      d += wget(px,c1,b,x) - wget(px,c2,b,x); }
    long before=0; for(int q=0;q<N;q++) if(q!=r) before+=paircount(r,q);
    L[r][c1]=b; L[r][c2]=a; posn[a]=c2; posn[b]=c1;
    long after=0; for(int q=0;q<N;q++) if(q!=r) after+=paircount(r,q);
    printf("swap c%d<->c%d a=%d b=%d pred=%d actual=%ld\n",c1,c2,a,b,d,after-before);
    L[r][c1]=a; L[r][c2]=b; posn[a]=c1; posn[b]=c2;
    cnt++;
  }
  return 0;
}
