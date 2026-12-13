#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#define MAXN 32
static int n;
static int L[MAXN][MAXN], pos[MAXN][MAXN];
static int bestL[MAXN][MAXN]; static int bestc=-1;
static unsigned long long rs;
static inline unsigned long long xr(){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int rnd(int m){ return (int)(xr()%(unsigned)m); }
static inline void setpos(int r){ for(int c=0;c<n;c++) pos[r][L[r][c]]=c; }
static int pc(int a,int b){int k=0;for(int c=0;c<n;c++){int cc=pos[b][L[a][c]]; if(L[a][cc]==L[b][c])k++;} return k>>1;}
static int total(){for(int r=0;r<n;r++)setpos(r); int t=0; for(int a=0;a<n;a++)for(int b=a+1;b<n;b++)t+=pc(a,b); return t;}
static void save(const char*path){FILE*f=fopen(path,"w");for(int r=0;r<n;r++){for(int c=0;c<n;c++){if(c)fprintf(f," ");fprintf(f,"%d",L[r][c]);}fprintf(f,"\n");}fclose(f);}
static void consider(const char*path){ if(bestc<0){ } }
static int latin_check(){ for(int r=0;r<n;r++){int s[MAXN]={0};for(int c=0;c<n;c++){if(s[L[r][c]])return 0;s[L[r][c]]=1;}} for(int c=0;c<n;c++){int s[MAXN]={0};for(int r=0;r<n;r++){if(s[L[r][c]])return 0;s[L[r][c]]=1;}} return 1;}
static void init_d20(){ for(int a=0;a<20;a++)for(int b=0;b<20;b++){int i1=a/2,j1=a%2,i2=b/2,j2=b%2; int i3=((i1+(j1?(10-i2)%10:i2))%10+10)%10; L[a][b]=i3*2+(j1^j2);} }
static void init_z2z2z5(){ for(int a=0;a<20;a++)for(int b=0;b<20;b++){int x=(a/4+b/4)%5; int u=(a%4)^(b%4); L[a][b]=x*4+u;} }
static void init_cyclic(){ int rp[MAXN],cp[MAXN],sp[MAXN]; for(int i=0;i<n;i++){rp[i]=i;cp[i]=i;sp[i]=i;}
  for(int i=n-1;i>0;i--){int j=rnd(i+1);int t=rp[i];rp[i]=rp[j];rp[j]=t;}
  for(int i=n-1;i>0;i--){int j=rnd(i+1);int t=cp[i];cp[i]=cp[j];cp[j]=t;}
  for(int i=n-1;i>0;i--){int j=rnd(i+1);int t=sp[i];sp[i]=sp[j];sp[j]=t;}
  for(int a=0;a<n;a++)for(int b=0;b<n;b++) L[rp[a]][cp[b]]=sp[(a+b)%n]; }
static void init_z4z5(){ /* cocyclic over Z4 fiber Z5 */
  for(int a=0;a<20;a++)for(int b=0;b<20;b++){ int i1=a/5,v1=a%5,i2=b/5,v2=b%5; int i3=(i1+i2)%4; int f=((i1*i2)%5); L[a][b]=i3*5+((v1+v2+f)%5);} }
static int R[MAXN],C[MAXN];
static void gen_trade(int k,int sym[],int Rr[],int Cc[]){
  int rp[8],cp[8],sp[8]; for(int i=0;i<k;i++){rp[i]=i;cp[i]=i;sp[i]=i;}
  for(int i=k-1;i>0;i--){int j=rnd(i+1);int t=rp[i];rp[i]=rp[j];rp[j]=t;}
  for(int i=k-1;i>0;i--){int j=rnd(i+1);int t=cp[i];cp[i]=cp[j];cp[j]=t;}
  for(int i=k-1;i>0;i--){int j=rnd(i+1);int t=sp[i];sp[i]=sp[j];sp[j]=t;}
  int mode = (k==4)? rnd(2):0;
  for(int i=0;i<k;i++)for(int j=0;j<k;j++){
    int v;
    if(mode==0) v=(i+j)%k;
    else v=(((i>>1)+(j>>1))&1)*2 + ((i&1)^(j&1)); /* Z2xZ2 style: rows/cols 2-bit */
    L[Rr[rp[i]]][Cc[cp[j]]] = sym[sp[v]];
  }
}
int DBG=0;
int main(int argc,char**argv){
  n=atoi(argv[1]); int seed=atoi(argv[2]); const char* path=argv[3];
  long long iters=atoll(argv[4]); int initmode=atoi(argv[5]); int moveMask=atoi(argv[6]);
  double T0=atof(argv[7]), T1=atof(argv[8]); if(argc>9) DBG=atoi(argv[9]);
  rs=0x9E3779B97F4A7C15ULL*(unsigned long long)(seed+1)+0x1234567ULL;
  for(int i=0;i<64;i++) xr();
  if(initmode==0) init_d20(); else if(initmode==1) init_z2z2z5(); else if(initmode==2) init_cyclic(); else init_z4z5();
  int cur=total(); bestc=cur; memcpy(bestL,L,sizeof(L)); save(path);
  fprintf(stderr,"init %d latin=%d\n",cur,latin_check());
  double T=T0;
  long long period=iters/10; if(period<1000) period=1000;
  double cool=pow(T1/T0, 1.0/10.0);
  for(long long it=0; it<iters; it++){
    if(it>0 && it%period==0) { T*=cool; if(T<T1)T=T1; }
    int delta=0;
    int mv=rnd(100);
    if((moveMask&1) && mv<25){
      /* 2x m trade: two rows, random cycle of sigma_ab */
      int a=rnd(n),b=rnd(n); while(b==a)b=rnd(n);
      /* sigma: c -> pos[b][L[a][c]] ; find cycles */
      int sig[MAXN]; for(int c=0;c<n;c++) sig[c]=pos[b][L[a][c]];
      int seen[MAXN]={0}; int cycles[64][MAXN]; int cl[64]; int nc=0;
      for(int c=0;c<n;c++) if(!seen[c]){ int len=0,x=c; while(!seen[x]){seen[x]=1;cycles[nc][len++]=x;x=sig[x];} cl[nc]=len; nc++; }
      int pick=rnd(nc); int m=cl[pick];
      if(m<2){ continue; }
      int oldsum=0;
      for(int x=0;x<n;x++) if(x!=a&&x!=b){ oldsum += (x<a)?pc(x,a):pc(a,x); oldsum += (x<b)?pc(x,b):pc(b,x);} oldsum+=pc(a,b);
      for(int i=0;i<m;i++){int c=cycles[pick][i]; int t=L[a][c]; L[a][c]=L[b][c]; L[b][c]=t;}
      setpos(a);setpos(b);
      int newsum=0;
      for(int x=0;x<n;x++) if(x!=a&&x!=b){ newsum += (x<a)?pc(x,a):pc(a,x); newsum += (x<b)?pc(x,b):pc(b,x);} newsum+=pc(a,b);
      delta=newsum-oldsum;
      if(delta>=0 || (double)(xr()%1000000)/1e6 < exp((double)delta/T)){ cur+=delta; }
      else { for(int i=0;i<m;i++){int c=cycles[pick][i]; int t=L[a][c]; L[a][c]=L[b][c]; L[b][c]=t;} setpos(a);setpos(b); }
    } else if((moveMask&2) && mv<55){
      /* k x k latin trade */
      int k=(rnd(3)==0)?4:((rnd(2)==0)?3:2);
      if(n<5) k=2;
      int used[MAXN]={0};
      for(int i=0;i<k;i++){int r;do{r=rnd(n);}while(used[r]);used[r]=1;R[i]=r;}
      int used2[MAXN]={0};
      for(int i=0;i<k;i++){int c;do{c=rnd(n);}while(used2[c]);used2[c]=1;C[i]=c;}
      int ok=1; int sy[MAXN]={0};
      for(int i=0;i<k&&ok;i++){int sn[MAXN]={0};for(int j=0;j<k;j++){int s=L[R[i]][C[j]];if(sn[s]){ok=0;break;}sn[s]=1;sy[s]=1;}}
      for(int j=0;j<k&&ok;j++){int sn[MAXN]={0};for(int i=0;i<k;i++){int s=L[R[i]][C[j]];if(sn[s]){ok=0;break;}sn[s]=1;}}
      if(!ok) continue;
      int cnt=0;for(int i=0;i<n;i++)if(sy[i])cnt++; if(cnt!=k) continue;
      int sym2[8];int m2=0;for(int i=0;i<n;i++)if(sy[i])sym2[m2++]=i;
      int oldv[8][8]; for(int i=0;i<k;i++)for(int j=0;j<k;j++) oldv[i][j]=L[R[i]][C[j]];
      int oldsum=0;
      for(int x=0;x<n;x++){int xi=0;for(int i=0;i<k;i++)if(R[i]==x)xi=1;
        for(int y=x+1;y<n;y++){int yi=0;for(int i=0;i<k;i++)if(R[i]==y)yi=1; if(xi||yi) oldsum+=pc(x,y);}}
      gen_trade(k,sym2,R,C);
      for(int i=0;i<k;i++) setpos(R[i]);
      int newsum=0;
      for(int x=0;x<n;x++){int xi=0;for(int i=0;i<k;i++)if(R[i]==x)xi=1;
        for(int y=x+1;y<n;y++){int yi=0;for(int i=0;i<k;i++)if(R[i]==y)yi=1; if(xi||yi) newsum+=pc(x,y);}}
      delta=newsum-oldsum;
      if(delta>=0 || (double)(xr()%1000000)/1e6 < exp((double)delta/T)){ cur+=delta; }
      else { for(int i=0;i<k;i++)for(int j=0;j<k;j++) L[R[i]][C[j]]=oldv[i][j]; for(int i=0;i<k;i++) setpos(R[i]); }
    } else if((moveMask&4) && mv<80){
      /* symbol s,t cycle trade: swap s<->t on one cycle */
      int s=rnd(n),t=rnd(n); while(t==s)t=rnd(n);
      /* build cycles over cells containing s or t */
      int r1[MAXN],r2[MAXN];
      for(int r=0;r<n;r++){ r1[r]=pos[r][s]; r2[r]=pos[r][t]; }
      /* graph: each row r links r1[r]<->r2[r]; each column c links the two rows */
      int vis[MAXN][MAXN]; memset(vis,0,sizeof(vis));
      /* pick random start cell */
      int sr=rnd(n), sc=(rnd(2)? r1[sr]: r2[sr]);
      /* traverse cycle */
      int cr=sr, cc=sc; int path[MAXN][2]; int len=0; int phase=0;
      do{
        path[len][0]=cr; path[len][1]=cc; len++;
        if(phase==0){ cc = (cc==r1[cr])? r2[cr] : r1[cr]; }
        else { int a1=-1,a2=-1; for(int r=0;r<n;r++){ if(r1[r]==cc) a1=r; if(r2[r]==cc) a2=r; } cr=(a1==cr)?a2:a1; }
        phase^=1;
      } while(!(cr==sr&&cc==sc) && len<MAXN-1);
      if(len>MAXN-2) continue;
      if(len<4) continue;
      int oldsum=0; int changed[MAXN]={0}; if(DBG){ FILE*f=fopen("/work/pre.txt","w"); for(int r=0;r<n;r++){for(int c=0;c<n;c++)fprintf(f,"%d ",L[r][c]);fprintf(f,"\n");} fclose(f);}
      for(int i=0;i<len;i++) changed[path[i][0]]=1;
      for(int x=0;x<n;x++){ if(!changed[x])continue; for(int y=x+1;y<n;y++) oldsum+=pc(x,y);}
      for(int i=0;i<len;i++){int r=path[i][0],c=path[i][1]; L[r][c]=(L[r][c]==s)?t:s;}
      for(int x=0;x<n;x++) if(changed[x]) setpos(x);
      int newsum=0;
      for(int x=0;x<n;x++){ if(!changed[x])continue; for(int y=x+1;y<n;y++) newsum+=pc(x,y);}
      delta=newsum-oldsum;
      if(delta>=0 || (double)(xr()%1000000)/1e6 < exp((double)delta/T)){ cur+=delta; if(DBG){FILE*f=fopen("/work/post.txt","w"); for(int r=0;r<n;r++){for(int c=0;c<n;c++)fprintf(f,"%d ",L[r][c]);fprintf(f,"\n");}fclose(f);} }
      else { for(int i=0;i<len;i++){int r=path[i][0],c=path[i][1]; L[r][c]=(L[r][c]==s)?t:s;} for(int x=0;x<n;x++) if(changed[x]) setpos(x); }
    } else {
      /* random isotopy-ish: permute two rows entirely (no count change) to diversify: skip */
      continue;
    }
    if(DBG){ int t=total(); if(t!=cur){ printf("MISMATCH it=%lld mv=%d cur=%d t=%d latin=%d\n",it,mv,cur,t,latin_check()); return 1; } }
    if(cur>bestc){ bestc=cur; memcpy(bestL,L,sizeof(L)); memcpy(L,bestL,sizeof(L)); 
      /* write file with bestL */
      FILE*f=fopen(path,"w"); for(int r=0;r<n;r++){for(int c=0;c<n;c++){if(c)fprintf(f," ");fprintf(f,"%d",L[r][c]);}fprintf(f,"\n");} fclose(f);
      fprintf(stderr,"best %d at it %lld T=%g\n",bestc,it,T);
    }
  }
  printf("best %d latin=%d\n",bestc,latin_check());
  return 0;
}
