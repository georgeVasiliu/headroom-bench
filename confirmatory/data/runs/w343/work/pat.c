/* Search periodic step-pattern walks in the torus for longest chordless prefix. */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static int DIM[3]={7,8,9};
static int N;
static int nb[504][6];
static int pos_[504];
static int pathv[600];
static int step_[200]; /* encoded: axis*2 + sign */
static int P;

static inline int vert_step(int v,int s){
  int z=v%9; int t=v/9; int y=t%8; int x=t/8;
  int ax=s>>1, sg=(s&1)?1:-1;
  int c[3]={x,y,z};
  c[ax]=(c[ax]+sg+DIM[ax])%DIM[ax];
  return (c[0]*8+c[1])*9+c[2];
}

static int evaluate(int P_,int*outpath){
  int i,v=0,len=1,t;
  for(i=0;i<N;i++) pos_[i]=-1;
  pos_[0]=0; if(outpath) outpath[0]=0;
  for(t=0;t<599;t++){
    v=vert_step(v,step_[t%P_]);
    if(pos_[v]>=0) break;
    int chord=0,k;
    for(k=0;k<6;k++){ int u=nb[v][k]; int p=pos_[u]; if(p>=0 && p!=len-1){ chord=1; break; } }
    if(chord) break;
    pos_[v]=len; if(outpath) outpath[len]=v; len++;
  }
  return len;
}

static unsigned long long rs=88172645463325252ULL;
static inline unsigned long long rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int rndi(int n){ return (int)(rnd()%(unsigned long long)n); }

static int bestLen=0, bestP=0, bestStep[200], bestPath[600];

int main(int argc,char**argv){
  int i,j,k,x,y,z;
  int maxP = argc>1?atoi(argv[1]):8;
  long long hcIters = argc>2?atoll(argv[2]):2000000;
  rs = argc>3? strtoull(argv[3],0,10) : 1;
  rs=rs*2654435761ULL+1234567ULL; if(!rs)rs=1;
  N=504;
  for(x=0;x<7;x++)for(y=0;y<8;y++)for(z=0;z<9;z++){
    int v=(x*8+y)*9+z; k=0;
    nb[v][k++]=(((x+1)%7)*8+y)*9+z;
    nb[v][k++]=(((x+6)%7)*8+y)*9+z;
    nb[v][k++]=(x*8+(y+1)%8)*9+z;
    nb[v][k++]=(x*8+(y+7)%8)*9+z;
    nb[v][k++]=(x*8+y)*9+(z+1)%9;
    nb[v][k++]=(x*8+y)*9+(z+8)%9;
  }
  /* exhaustive over periods 1..maxP with pruning: build step by step (DFS over step sequences),
     evaluate full pattern at the end. 6^maxP is fine for maxP<=8 (1.7M). */
  for(P=1;P<=maxP;P++){
    long long total=1; for(i=0;i<P;i++) total*=6;
    long long code;
    for(code=0;code<total;code++){
      long long c=code;
      for(i=0;i<P;i++){ step_[i]=(int)(c%6); c/=6; }
      int len=evaluate(P,NULL);
      if(len>bestLen){
        bestLen=len; bestP=P; memcpy(bestStep,step_,P*sizeof(int));
        evaluate(P,bestPath);
        fprintf(stderr,"P=%d len=%d code=%lld\n",P,len,code);
      }
    }
  }
  /* hill climbing with longer periods */
  int Pmax=argc>4?atoi(argv[4]):24;
  long long it;
  for(it=0;it<hcIters;it++){
    int Pc=3+rndi(Pmax-2);
    for(i=0;i<Pc;i++) step_[i]=rndi(6);
    int cur=evaluate(Pc,NULL);
    int rounds=200;
    int r;
    for(r=0;r<rounds;r++){
      int save[200]; memcpy(save,step_,Pc*sizeof(int));
      int op=rndi(3);
      if(op==0){ int a=rndi(Pc); step_[a]=rndi(6); }
      else if(op==1){ int a=rndi(Pc),b=rndi(Pc); int t=step_[a]; step_[a]=step_[b]; step_[b]=t; }
      else { int a=rndi(Pc); step_[a]=(step_[a]+1+rndi(5))%6; }
      int nl=evaluate(Pc,NULL);
      if(nl>=cur){ cur=nl; } else { memcpy(step_,save,Pc*sizeof(int)); }
      if(cur>bestLen){
        bestLen=cur; bestP=Pc; memcpy(bestStep,step_,Pc*sizeof(int));
        evaluate(Pc,bestPath);
        fprintf(stderr,"HC P=%d len=%d it=%lld\n",Pc,cur,it);
      }
    }
  }
  printf("BESTLEN %d P=%d\n",bestLen,bestP);
  FILE*f=fopen("pat.txt","w");
  for(i=0;i<bestLen;i++){ int v=bestPath[i]; int zz=v%9; int t2=v/9; int yy=t2%8; int xx=t2/8; fprintf(f,"%d %d %d\n",xx,yy,zz); }
  fclose(f);
  FILE*g=fopen("pat_steps.txt","w");
  for(i=0;i<bestP;i++) fprintf(g,"%d ",bestStep[i]);
  fprintf(g,"\n"); fclose(g);
  return 0;
}
