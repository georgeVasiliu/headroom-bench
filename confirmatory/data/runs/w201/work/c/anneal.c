#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#define N 20
static int L[N][N];
static int tm[N][N];
static int cur;
static unsigned long long rs;
static inline unsigned long long rnd(){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int rndi(int n){ return (int)(rnd()%(unsigned)n); }

static int evalp(int r1,int r2){
  static int sig[N];
  for(int c=0;c<N;c++) sig[L[r1][c]]=L[r2][c];
  int cnt=0;
  for(int s=0;s<N;s++) if(sig[sig[s]]==s && sig[s]>s) cnt++;
  return cnt;
}
static int total(void){
  int tot=0;
  for(int a=0;a<N;a++)for(int b=a+1;b<N;b++){tm[a][b]=evalp(a,b);tot+=tm[a][b];}
  return tot;
}
static void save(const char*path,int tot){
  FILE*f=fopen(path,"w");
  for(int i=0;i<N;i++){for(int j=0;j<N;j++)fprintf(f,j==N-1?"%d\n":"%d ",L[i][j]);}
  fclose(f);
}
static int load(const char*path){
  FILE*f=fopen(path,"r"); if(!f) return 0;
  for(int i=0;i<N;i++)for(int j=0;j<N;j++) if(fscanf(f,"%d",&L[i][j])!=1){fclose(f);return 0;}
  fclose(f); return 1;
}
int main(int argc,char**argv){
  const char* start=argv[1]; const char* out=argv[2];
  long long iters=atoll(argv[3]); rs=strtoull(argv[4],0,10); double t0=atof(argv[5]); double t1=atof(argv[6]);
  load(start); cur=total();
  int best=cur; save(out,cur);
  int old1[N],old2[N],oldab;
  int colsel[N],ns;
  for(long long it=0; it<iters; it++){
    double T = t0*pow(t1/t0,(double)it/(double)iters);
    int a=rndi(N), b=rndi(N); while(b==a) b=rndi(N);
    // choose column subset
    int mode=rndi(100);
    if(mode<50){ ns=2; colsel[0]=rndi(N); do{colsel[1]=rndi(N);}while(colsel[1]==colsel[0]); }
    else { ns=0; int k=2+rndi(N-2); // random subset of size k
      int perm[N]; for(int i=0;i<N;i++)perm[i]=i;
      for(int i=0;i<k;i++){int j=i+rndi(N-i); int tmp=perm[i];perm[i]=perm[j];perm[j]=tmp; colsel[ns++]=perm[i];}
    }
    for(int i=0;i<ns;i++){int c=colsel[i]; int tmp=L[a][c]; L[a][c]=L[b][c]; L[b][c]=tmp;}
    // delta
    int nt=cur; int nx=0;
    for(int x=0;x<N;x++){ if(x==a||x==b) continue;
      int o1=(x<a)?tm[x][a]:tm[a][x];
      int o2=(x<b)?tm[x][b]:tm[b][x];
      int n1=evalp(a,x), n2=evalp(b,x);
      nt += n1+n2-o1-o2;
      if(n1!=o1) old1[nx]=x; else old1[nx]=-1;
      old2[nx]=o2; // store new? we need to restore; store new values in separate array
      nx++;
    }
    int oab=tm[a<b?a:b][a<b?b:a];
    int nab=evalp(a,b);
    nt += nab-oab;
    int delta=nt-cur;
    int accept = (delta>=0) || (rnd()%1000000 < (unsigned)(1000000.0*exp(delta/T)));
    if(accept){
      cur=nt;
      // update tm
      nx=0;
      for(int x=0;x<N;x++){ if(x==a||x==b) continue;
        int n1=evalp(a,x), n2=evalp(b,x);
        if(x<a)tm[x][a]=n1; else tm[a][x]=n1;
        if(x<b)tm[x][b]=n2; else tm[b][x]=n2;
      }
      if(a<b)tm[a][b]=nab; else tm[b][a]=nab;
      if(cur>best){best=cur; save(out,best);}
    } else {
      for(int i=0;i<ns;i++){int c=colsel[i]; int tmp=L[a][c]; L[a][c]=L[b][c]; L[b][c]=tmp;}
    }
    if((it&0xFFFFF)==0 && it>0){ fprintf(stderr,"it=%lld cur=%d best=%d\n",it,cur,best); }
  }
  fprintf(stderr,"FINAL cur=%d best=%d\n",cur,best);
  return 0;
}
