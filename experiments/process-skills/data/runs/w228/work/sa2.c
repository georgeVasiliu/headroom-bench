#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>
#define MAXN 40
static int n,L[MAXN][MAXN],pos[MAXN][MAXN],t[MAXN][MAXN];
static long long tot,best;
static unsigned long long rs;
static inline unsigned long long rnd(void){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return rs;}
static inline double rnd01(void){return (rnd()>>11)*(1.0/9007199254740992.0);}
static inline int tval(int r,int s){const int*ps=pos[s];const int*lr=L[r];int c,c2,cnt=0;
 for(c=0;c<n;c++){c2=ps[lr[c]];if(c2>c&&ps[lr[c2]]==c)cnt++;}return cnt;}
static void full(void){tot=0;for(int r=0;r<n;r++)for(int s=r+1;s<n;s++){int v=tval(r,s);t[r][s]=t[s][r]=v;tot+=v;}}
static int BL[MAXN][MAXN];
static void save(const char*f){FILE*g=fopen(f,"w");for(int r=0;r<n;r++){for(int c=0;c<n;c++)fprintf(g,"%d%s",BL[r][c],c==n-1?"\n":" ");}fclose(g);}
int main(int argc,char**argv){
 const char*inf=argv[1];const char*outf=argv[2];long long iters=atoll(argv[3]);
 double T0=atof(argv[4]),Tend=atof(argv[5]);rs=strtoull(argv[6],0,10)|1;
 FILE*f=fopen(inf,"r");char line[4096];int rows=0;n=0;
 while(fgets(line,sizeof line,f)){char*p=line;int c,v,col=0;while(sscanf(p,"%d%n",&v,&c)==1){L[rows][col++]=v;p+=c;}if(col>0){rows++;if(col>n)n=col;}}
 fclose(f);
 for(int r=0;r<n;r++)for(int c=0;c<n;c++)pos[r][L[r][c]]=c;
 full();best=tot;memcpy(BL,L,sizeof L);
 fprintf(stderr,"start n=%d tot=%lld\n",n,tot);
 int cnt[MAXN][MAXN],av[MAXN][2];
 static int oldt[MAXN][MAXN];
 for(long long it=0;it<iters;it++){
  double T=T0*pow(Tend/T0,(double)it/(double)iters);
  int r1=rnd()%n,r2=rnd()%n;if(r1==r2)continue;
  int type=(rnd()%100<50)?0:1;
  static int nr1[MAXN],nr2[MAXN];
  int k=0; static int cyc[MAXN];
  if(type==0){
    int sig[MAXN];for(int c=0;c<n;c++)sig[c]=pos[r2][L[r1][c]];
    static int vis[MAXN];memset(vis,0,sizeof vis);
    int st=rnd()%n;int x=st;while(!vis[x]){vis[x]=1;cyc[k++]=x;x=sig[x];}
    if(k<2)continue;
    if(k>n/2&&rnd01()<0.5)continue;
    for(int c=0;c<n;c++)nr1[c]=L[r1][c],nr2[c]=L[r2][c];
    for(int i=0;i<k;i++){int c=cyc[i];nr1[c]=L[r2][c];nr2[c]=L[r1][c];}
  } else {
    memset(cnt,0,sizeof(int)*MAXN*MAXN);
    for(int r=0;r<n;r++){if(r==r1||r==r2)continue;for(int c=0;c<n;c++)cnt[c][L[r][c]]++;}
    for(int c=0;c<n;c++){int a=0;for(int v=0;v<n;v++)if(!cnt[c][v])av[c][a++]=v;}
    static int nbr[MAXN][2][2]; /* per column: 2 entries (other, sym) */
    static int symcols[MAXN][2],nsy[MAXN];
    memset(nsy,0,sizeof nsy);
    for(int c=0;c<n;c++)for(int i=0;i<2;i++){int s=av[c][i];symcols[s][nsy[s]++]=c;}
    for(int c=0;c<n;c++)for(int i=0;i<2;i++){int s=av[c][i];int a=symcols[s][0],b=symcols[s][1];
      nbr[c][i][0]=(a==c?b:a);nbr[c][i][1]=s;}
    static int visc[MAXN];memset(visc,0,sizeof visc);
    static int cl[MAXN][MAXN],sl[MAXN][MAXN],nc;
    nc=0;
    for(int s0=0;s0<n;s0++){if(visc[s0])continue;int cols[MAXN],syms[MAXN],kk=0;int cur=s0,prev=-1;
      while(1){visc[cur]=1;cols[kk]=cur;int nx=(nbr[cur][0][0]!=prev)?nbr[cur][0][1]:nbr[cur][1][1];
        syms[kk]=nx;kk++;int a=symcols[nx][0],b=symcols[nx][1];int d=(a==cur?b:a);prev=nx;cur=d;if(cur==s0)break;}
      for(int j=0;j<kk;j++){cl[nc][j]=cols[j];sl[nc][j]=syms[j];}
      cl[nc][kk]=kk;nc++;}
    for(int c=0;c<n;c++)nr1[c]=L[r1][c],nr2[c]=L[r2][c];
    for(int i=0;i<nc;i++){int L2=cl[i][n];int bit=rnd()&1;
      for(int j=0;j<L2;j++){int c=cl[i][j];int s=(bit==0)?sl[i][j]:sl[i][(j-1+L2)%L2];nr1[c]=s;}}
    for(int c=0;c<n;c++){int s=nr1[c];nr2[c]=(av[c][0]==s)?av[c][1]:av[c][0];}
  }
  /* save old t */
  for(int s=0;s<n;s++)if(s!=r1&&s!=r2){oldt[r1][s]=t[r1][s];oldt[r2][s]=t[r2][s];}
  int o12=t[r1][r2];
  static int or1[MAXN],or2[MAXN];for(int c=0;c<n;c++){or1[c]=L[r1][c];or2[c]=L[r2][c];}
  /* apply */
  for(int c=0;c<n;c++){L[r1][c]=nr1[c];L[r2][c]=nr2[c];pos[r1][nr1[c]]=c;pos[r2][nr2[c]]=c;}
  int delta=0;
  for(int s=0;s<n;s++)if(s!=r1&&s!=r2){int v1=tval(r1,s),v2=tval(r2,s);
    delta+=v1-oldt[r1][s]+v2-oldt[r2][s];t[r1][s]=t[s][r1]=v1;t[r2][s]=t[s][r2]=v2;}
  {int v=tval(r1,r2);delta+=v-o12;t[r1][r2]=t[r2][r1]=v;}
  if(delta>=0||rnd01()<exp(delta/T)){tot+=delta;
    if(tot>best){best=tot;memcpy(BL,L,sizeof L);save(outf);fprintf(stderr,"it=%lld best=%lld T=%.2f\n",it,best,T);}}
  else{
    for(int c=0;c<n;c++){L[r1][c]=or1[c];L[r2][c]=or2[c];pos[r1][or1[c]]=c;pos[r2][or2[c]]=c;}
    for(int s=0;s<n;s++)if(s!=r1&&s!=r2){t[r1][s]=t[s][r1]=oldt[r1][s];t[r2][s]=t[s][r2]=oldt[r2][s];}
    t[r1][r2]=t[r2][r1]=o12;
  }
 }
 fprintf(stderr,"done best=%lld\n",best);save(outf);return 0;}
