#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>
#define MAXN 24
int n;
int L[MAXN][MAXN];
int T[MAXN][MAXN];
static unsigned long long rs;
static inline unsigned rnd(){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return (unsigned)(rs>>16);}
int tcalc(int r1,int r2){
  static int pi[MAXN]; static int vis[MAXN];
  for(int c=0;c<n;c++) pi[L[r1][c]]=L[r2][c];
  for(int i=0;i<n;i++) vis[i]=0;
  int cnt=0;
  for(int i=0;i<n;i++) if(!vis[i]){int y=i,len=0;while(!vis[y]){vis[y]=1;len++;y=pi[y];}if(len==2)cnt++;}
  return cnt;
}
long long total;
void fullinit(){ total=0; for(int i=0;i<n;i++)for(int j=i+1;j<n;j++){int t=tcalc(i,j);T[i][j]=T[j][i]=t;total+=t;} }
int R[3];
void recompute_apply(int k){
  long long old=0,new_=0;
  for(int a=0;a<k;a++)for(int b=a+1;b<k;b++) old+=T[R[a]][R[b]];
  for(int a=0;a<k;a++)for(int x=0;x<n;x++) if(x!=R[a]) {int f=0;for(int b=0;b<k;b++) if(R[b]==x)f=1; if(!f) old+=T[R[a]][x];}
  for(int a=0;a<k;a++)for(int b=a+1;b<k;b++){int t=tcalc(R[a],R[b]);T[R[a]][R[b]]=T[R[b]][R[a]]=t;new_+=t;}
  for(int a=0;a<k;a++)for(int x=0;x<n;x++){int f=0;for(int b=0;b<k;b++) if(R[b]==x)f=1; if(!f){int t=tcalc(R[a],x);T[R[a]][x]=T[x][R[a]]=t;new_+=t;}}
  total += new_-old;
}
void readfile(const char*p){FILE*f=fopen(p,"r");for(int i=0;i<n;i++)for(int j=0;j<n;j++)if(fscanf(f,"%d",&L[i][j])!=1){}fclose(f);}
void writefile(const char*p){FILE*f=fopen(p,"w");for(int i=0;i<n;i++){for(int j=0;j<n;j++)fprintf(f,j?" %d":"%d",L[i][j]);fprintf(f,"\n");}fclose(f);}
int main(int argc,char**argv){
  n=atoi(argv[1]); double secs=atof(argv[2]); rs=atoll(argv[3]);
  if(argc>4) readfile(argv[4]); else for(int i=0;i<n;i++)for(int j=0;j<n;j++)L[i][j]=(i+j)%n;
  fullinit();
  long long best=total; writefile("best_a.txt");
  clock_t st=clock(); double T0=3.0,T1=0.15;
  long long it=0, sincebest=0;
  int buf[MAXN][MAXN];
  while(1){
    it++;
    if((it&1023)==0){ double el=(double)(clock()-st)/CLOCKS_PER_SEC; if(el>secs)break; }
    double frac=0; 
    // temperature
    double el=(double)(clock()-st)/CLOCKS_PER_SEC;
    double T=T0*pow(T1/T0, el/secs);
    int r1=rnd()%n, c1=rnd()%n, c2=rnd()%n;
    if(c1==c2){continue;}
    int x=L[r1][c1], y=L[r1][c2];
    // find r2 with L[r2][c2]==x
    int r2=-1; for(int r=0;r<n;r++) if(L[r][c2]==x){r2=r;break;}
    if(r2==r1) continue;
    int c3=-1; for(int c=0;c<n;c++) if(L[r2][c]==y){c3=c;break;}
    int k, mode, r3=-1;
    int s1,s2,s3,s4;
    if(c3==c1){
      // intercalate swap on rows r1,r2 cols c1,c2
      mode=1; R[0]=r1;R[1]=r2; k=2;
      int a=L[r1][c1],b=L[r1][c2];
      L[r1][c1]=b;L[r1][c2]=a;L[r2][c1]=a;L[r2][c2]=b;
    } else {
      r3=-1; for(int r=0;r<n;r++) if(L[r][c3]==x){r3=r;break;}
      if(r3<0||L[r3][c1]!=y){continue;}
      mode=2; R[0]=r1;R[1]=r2;R[2]=r3; k=3;
      L[r1][c1]=y;L[r1][c2]=x; L[r2][c2]=y;L[r2][c3]=x; L[r3][c3]=y;L[r3][c1]=x;
    }
    long long prev=total;
    recompute_apply(k);
    long long d=total-prev;
    int acc = (d>=0) || ((double)(rnd()%1000000)/1000000.0 < exp((double)d/T));
    if(!acc){ // undo
      if(mode==1){int a=L[r1][c1],b=L[r1][c2];L[r1][c1]=b;L[r1][c2]=a;L[r2][c1]=a;L[r2][c2]=b;}
      else{L[r1][c1]=x;L[r1][c2]=y;L[r2][c2]=x;L[r2][c3]=y;L[r3][c3]=x;L[r3][c1]=y;}
      recompute_apply(k);
    } else if(total>best){best=total;writefile("best_a.txt");}
  }
  printf("n=%d best=%lld iters=%lld\n",n,best,it);
  return 0;
}
