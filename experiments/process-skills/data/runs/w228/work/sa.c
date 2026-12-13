#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>

#define MAXN 40
static int n;
static int L[MAXN][MAXN];
static int pos[MAXN][MAXN];
static int t[MAXN][MAXN];
static long long tot;
static unsigned long long rs;
static inline unsigned long long rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline double rnd01(void){ return (rnd()>>11)*(1.0/9007199254740992.0); }

static inline int tval(int r,int s){
    const int *ps=pos[s]; const int *lr=L[r];
    int c,c2,cnt=0;
    for(c=0;c<n;c++){ c2=ps[lr[c]]; if(c2>c && ps[lr[c2]]==c) cnt++; }
    return cnt;
}

static void full(void){
    tot=0;
    for(int r=0;r<n;r++) for(int s=r+1;s<n;s++){ int v=tval(r,s); t[r][s]=t[s][r]=v; tot+=v; }
}

static int old1[MAXN], old2[MAXN], old12;
static int cyc[MAXN];

/* returns delta, applies move if accept==1 handled outside; here we apply and return delta */
static int trymove(int r1,int r2,int *kout, double T, int *accepted);

int main(int argc,char**argv){
    /* args: infile outfile iters T0 Tend seed pshort */
    const char* inf=argv[1]; const char* outf=argv[2];
    long long iters=atoll(argv[3]);
    double T0=atof(argv[4]), Tend=atof(argv[5]);
    rs=strtoull(argv[6],0,10)|1;
    double pshort=atof(argv[7]);
    FILE*f=fopen(inf,"r");
    char line[4096];
    int rows=0;
    f=fopen(inf,"r"); rows=0; n=0;
    while(fgets(line,sizeof line,f)){ char*p=line; int c,v,col=0; while(sscanf(p,"%d%n",&v,&c)==1){ L[rows][col++]=v; p+=c;} if(col>0){rows++; if(col>n)n=col;} }
    fclose(f);
    if(rows!=n){ printf("bad file\n"); return 1; }
    for(int r=0;r<n;r++) for(int c=0;c<n;c++) pos[r][L[r][c]]=c;
    full();
    printf("start n=%d tot=%lld\n",n,tot);
    fflush(stdout);
    long long best=tot; static int BL[MAXN][MAXN]; memcpy(BL,L,sizeof L);
    long long att=0;
    for(long long it=0; it<iters; it++){
        double frac=(double)it/(double)iters;
        double T=T0*pow(Tend/T0,frac);
        int r1=rnd()%n, r2=rnd()%n; if(r1==r2) continue;
        /* build sigma */
        int sig[MAXN]; for(int c=0;c<n;c++) sig[c]=pos[r2][L[r1][c]];
        /* collect cycles; maybe pick short */
        static int vis[MAXN]; memset(vis,0,sizeof vis);
        int nc=0; static int cycs[MAXN][MAXN]; static int cl[MAXN];
        for(int c=0;c<n;c++) if(!vis[c]){ int k=0,x=c; while(!vis[x]){vis[x]=1; cycs[nc][k++]=x; x=sig[x];} cl[nc]=k; nc++; }
        int pick=-1;
        if(rnd01()<pshort){ int bestk=99; for(int i=0;i<nc;i++) if(cl[i]>=2&&cl[i]<bestk){bestk=cl[i];pick=i;} }
        if(pick<0){ int cnt2=0; for(int i=0;i<nc;i++) if(cl[i]>=2) cnt2++; if(cnt2==0) continue; int j=rnd()%cnt2; for(int i=0;i<nc;i++) if(cl[i]>=2){ if(j--==0){pick=i;break;} } }
        if(pick<0) continue;
        int k=cl[pick]; for(int i=0;i<k;i++) cyc[i]=cycs[pick][i];
        /* save old */
        for(int s=0;s<n;s++) if(s!=r1&&s!=r2){ old1[s]=t[r1][s]; old2[s]=t[r2][s]; }
        old12=t[r1][r2];
        /* apply */
        for(int i=0;i<k;i++){ int c=cyc[i]; int a=L[r1][c],b=L[r2][c]; L[r1][c]=b; L[r2][c]=a; pos[r1][b]=c; pos[r2][a]=c; }
        int delta=0;
        for(int s=0;s<n;s++) if(s!=r1&&s!=r2){
            int v1=tval(r1,s), v2=tval(r2,s);
            delta+=v1-old1[s]; delta+=v2-old2[s];
            t[r1][s]=t[s][r1]=v1; t[r2][s]=t[s][r2]=v2;
        }
        { int v=tval(r1,r2); delta+=v-old12; t[r1][r2]=t[r2][r1]=v; }
        int acc = (delta>=0) || (rnd01() < exp(delta/T));
        if(acc){ tot+=delta; att++; if(tot>best){ best=tot; memcpy(BL,L,sizeof L);
                FILE*g=fopen(outf,"w"); for(int r=0;r<n;r++){for(int c=0;c<n;c++) fprintf(g,"%d%s",L[r][c],c==n-1?"\n":" ");} fclose(g);
                printf("it=%lld best=%lld T=%.3f\n",it,best,T); fflush(stdout);} }
        else{
            /* undo */
            for(int i=0;i<k;i++){ int c=cyc[i]; int a=L[r1][c],b=L[r2][c]; L[r1][c]=b; L[r2][c]=a; pos[r1][b]=c; pos[r2][a]=c; }
            for(int s=0;s<n;s++) if(s!=r1&&s!=r2){ t[r1][s]=t[s][r1]=old1[s]; t[r2][s]=t[s][r2]=old2[s]; }
            t[r1][r2]=t[r2][r1]=old12;
        }
    }
    printf("final best=%lld\n",best);
    FILE*g=fopen(outf,"w"); for(int r=0;r<n;r++){for(int c=0;c<n;c++) fprintf(g,"%d%s",BL[r][c],c==n-1?"\n":" ");} fclose(g);
    return 0;
}
