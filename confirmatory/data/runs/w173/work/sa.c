#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include <math.h>
static int N;
static int L[24][24], pos[24][24];
static unsigned long long rs;
static inline unsigned long long rnd(){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int pc(int r,int s){ // #2-cycles of A_r^-1 A_s
  int cnt=0,c,c1,c2;
  for(c=0;c<N;c++){ c1=pos[r][L[s][c]]; if(c1>c){ c2=pos[r][L[s][c1]]; if(c2==c)cnt++; } }
  return cnt;
}
static long total(){ long t=0; for(int r=0;r<N;r++)for(int s=r+1;s<N;s++)t+=pc(r,s); return t; }
static void setpos(){ for(int r=0;r<N;r++)for(int c=0;c<N;c++)pos[r][L[r][c]]=c; }
static void save(const char*fn){ FILE*f=fopen(fn,"w"); for(int r=0;r<N;r++){for(int c=0;c<N;c++)fprintf(f,"%d%c",L[r][c],c==N-1?'\n':' ');} fclose(f); }
int main(int argc,char**argv){
  N=atoi(argv[1]); int seed=atoi(argv[2]); double tlim=atof(argv[3]); const char*out=argv[4]; int init=atoi(argv[5]);
  rs=seed*2654435761u+12345;
  // init
  if(init==0){ for(int r=0;r<N;r++)for(int c=0;c<N;c++)L[r][c]=(r+c)%N; }
  else if(init==1){ // dihedral-like: elements (x,h) x in Z_{N/2}, h in Z2 ; product (x,h)*(y,g)=(x+ (h? -y: y), h^g)
    int M=N/2; for(int r=0;r<N;r++){int x=r/M,h=r%M; h=r>=M; x=r%M; for(int c=0;c<N;c++){int y=c%M,g=c>=M; int s=(h==0)?1:-1; int x2=((x+s*y)%M+M)%M; L[r][c]=x2*2+(h^g);} }
  }
  else if(init==2){ // random latin square by greedy backtracking-free: rows = random permutations with column checks (retry)
    for(int r=0;r<N;r++){ int ok=0; while(!ok){ int p[24]; for(int i=0;i<N;i++)p[i]=i; for(int i=N-1;i>0;i--){int j=rnd()%(i+1); int t=p[i];p[i]=p[j];p[j]=t;}
        ok=1; for(int c=0;c<N;c++){for(int rr=0;rr<r;rr++) if(L[rr][c]==p[c]){ok=0;break;} if(!ok)break;} if(ok)for(int c=0;c<N;c++)L[r][c]=p[c]; } }
  }
  setpos();
  long best=total(), cur=best; save(out);
  double T0=atof(argv[6]), T1=0.02; long iters=0; clock_t st=clock();
  int cyc[24];
  while(1){
    if((iters&1023)==0){ double el=(double)(clock()-st)/CLOCKS_PER_SEC; if(el>tlim){break;} }
    double frac; { double el=(double)(clock()-st)/CLOCKS_PER_SEC; frac=el/tlim; }
    double Temp=T0*pow(T1/T0,frac);
    int r=rnd()%N, s=rnd()%N; if(r==s)continue;
    if(rnd()&1){ int t=r; r=s; s=t; }
    // cycle of phi at random column
    int c0=rnd()%N; int len=0; int c=c0;
    do { cyc[len++]=c; c=pos[r][L[s][c]]; } while(c!=c0 && len<N);
    // old counts for affected pairs
    long old=0, nw=0; int t;
    for(t=0;t<N;t++){ if(t==r||t==s)continue; old+=pc(r,t); old+=pc(s,t); }
    for(int i=0;i<len;i++){ int cc=cyc[i]; int a=L[r][cc],b=L[s][cc]; L[r][cc]=b; L[s][cc]=a; pos[r][b]=cc; pos[s][a]=cc; }
    for(t=0;t<N;t++){ if(t==r||t==s)continue; nw+=pc(r,t); nw+=pc(s,t); }
    long d=nw-old;
    int acc=0;
    if(d>=0)acc=1; else { double pr=exp((double)d/Temp); if((double)(rnd()%1000000)/1000000.0 < pr) acc=1; }
    if(acc){ cur+=d; if(cur>best){best=cur; save(out);} }
    else { for(int i=0;i<len;i++){ int cc=cyc[i]; int a=L[r][cc],b=L[s][cc]; L[r][cc]=b; L[s][cc]=a; pos[r][b]=cc; pos[s][a]=cc; } }
    iters++;
  }
  printf("N=%d init=%d best=%ld iters=%ld\n",N,init,best,iters);
  return 0;
}
