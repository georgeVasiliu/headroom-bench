#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>
#define MX 24
int n;
int L[MX][MX],TT[MX][MX],best[MX][MX];
long long bestScore=0;
unsigned long long rs=88172645463325252ULL;
static inline unsigned long long xr(){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs;}
static inline int rnd(int m){ return (int)(xr()%(unsigned)m);}
static inline double rndd(){ return (xr()>>11)*(1.0/9007199254740992.0);}
int PERF=1;
static inline int contrib(int i,int j){
    int pos[MX],c,s,t,cnt=0;
    for(c=0;c<n;c++) pos[L[i][c]]=c;
    for(s=0;s<n;s++){ t=L[j][pos[s]]; if(t!=s && L[j][pos[t]]==s) cnt++; }
    {int cc=cnt>>1; return PERF?(cc==n/2?100:cc):cc;}
}
static long long fullscore(){ long long t=0; int i,j; for(i=0;i<n;i++)for(j=i+1;j<n;j++) t+=contrib(i,j); return t;}
static void savebest(const char*p){ FILE*f=fopen(p,"w"); int i,j;
    for(i=0;i<n;i++){for(j=0;j<n;j++){if(j)fputc(' ',f);fprintf(f,"%d",best[i][j]);}fputc('\n',f);} fclose(f);}
int main(int argc,char**argv){
    n=atoi(argv[1]); int iters=atoi(argv[2]); double T0=atof(argv[3]),T1=atof(argv[4]);
    int restart=atoi(argv[5]); const char*init=argv[6];
    rs^=(unsigned long long)(restart*2654435761u+12345+n*7919);
    int i,j,c;
    FILE*f=fopen(init,"r"); if(!f){printf("noinit\n");return 1;}
    for(i=0;i<n;i++)for(j=0;j<n;j++) if(fscanf(f,"%d",&L[i][j])!=1) return 1;
    fclose(f);
    for(i=0;i<n;i++)for(j=0;j<n;j++) TT[j][i]=L[i][j];
    if(restart>0){
        int p[MX],tmp[MX][MX];
        for(i=0;i<n;i++)p[i]=i; for(i=n-1;i>0;i--){int k=rnd(i+1);int t=p[i];p[i]=p[k];p[k]=t;}
        for(i=0;i<n;i++)for(j=0;j<n;j++) tmp[i][j]=L[p[i]][j]; memcpy(L,tmp,sizeof(tmp));
        {int q[MX];for(j=0;j<n;j++)q[j]=j;for(j=n-1;j>0;j--){int k=rnd(j+1);int t=q[j];q[j]=q[k];q[k]=t;}
         for(i=0;i<n;i++)for(j=0;j<n;j++) tmp[i][j]=L[i][q[j]];} memcpy(L,tmp,sizeof(tmp));
        int sp[MX]; for(i=0;i<n;i++)sp[i]=i; for(i=n-1;i>0;i--){int k=rnd(i+1);int t=sp[i];sp[i]=sp[k];sp[k]=t;}
        for(i=0;i<n;i++)for(j=0;j<n;j++) L[i][j]=sp[L[i][j]];
        for(i=0;i<n;i++)for(j=0;j<n;j++) TT[j][i]=L[i][j];
    }
    long long cur=fullscore(); memcpy(best,L,sizeof(L)); bestScore=cur;
    double Tc=T0, cool=pow(T1/T0,1.0/(double)iters);
    int cyc[MX][MX],cl[MX],inS[MX],A[MX][MX];
    for(int it=0;it<iters;it++){
        Tc*=cool;
        int isCol=(rnd(4)==0);
        if(isCol){ for(i=0;i<n;i++)for(j=0;j<n;j++)A[j][i]=L[i][j]; memcpy(L,A,sizeof(A)); for(i=0;i<n;i++)for(j=0;j<n;j++)TT[j][i]=L[i][j];}
        int i1=rnd(n),i2=rnd(n); if(i1==i2){ i2=(i1+1+rnd(n-1))%n; }
        int pos[MX],sig[MX];
        for(c=0;c<n;c++) pos[L[i2][c]]=c;
        for(c=0;c<n;c++) sig[c]=pos[L[i1][c]];
        int seen[MX]; for(c=0;c<n;c++) seen[c]=0; int nc=0;
        for(c=0;c<n;c++) if(!seen[c]){int len=0,x=c;while(!seen[x]){seen[x]=1;cyc[nc][len++]=x;x=sig[x];}cl[nc++]=len;}
        for(c=0;c<n;c++) inS[c]=0; int any=0;
        for(int k=0;k<nc;k++) if(cl[k]>=2&&(rnd(2)==0)){any=1;for(int q=0;q<cl[k];q++)inS[cyc[k][q]]=1;}
        if(!any){ int cand[MX],cn=0; for(int k=0;k<nc;k++) if(cl[k]>=2) cand[cn++]=k;
            if(!cn){ if(isCol){for(i=0;i<n;i++)for(j=0;j<n;j++)A[j][i]=L[i][j]; memcpy(L,A,sizeof(A)); for(i=0;i<n;i++)for(j=0;j<n;j++)TT[j][i]=L[i][j];} continue;}
            int k=cand[rnd(cn)]; for(int q=0;q<cl[k];q++)inS[cyc[k][q]]=1; }
        long long oc=0,nw=0;
        for(int k=0;k<n;k++){ if(k!=i1)oc+=contrib(i1,k); if(k!=i2)oc+=contrib(i2,k);}
        for(c=0;c<n;c++) if(inS[c]){int t=L[i1][c];L[i1][c]=L[i2][c];L[i2][c]=t;}
        for(c=0;c<n;c++) if(inS[c]){int t=TT[c][i1];TT[c][i1]=TT[c][i2];TT[c][i2]=t;}
        for(int k=0;k<n;k++){ if(k!=i1)nw+=contrib(i1,k); if(k!=i2)nw+=contrib(i2,k);}
        long long d=nw-oc;
        if(d>=0||rndd()<exp((double)d/Tc)){ cur+=d; if(cur>bestScore){bestScore=cur; memcpy(best,L,sizeof(L));} }
        else { for(c=0;c<n;c++) if(inS[c]){int t=L[i1][c];L[i1][c]=L[i2][c];L[i2][c]=t;}
               for(c=0;c<n;c++) if(inS[c]){int t=TT[c][i1];TT[c][i1]=TT[c][i2];TT[c][i2]=t;} }
        if(isCol){ for(i=0;i<n;i++)for(j=0;j<n;j++)A[j][i]=L[i][j]; memcpy(L,A,sizeof(A)); for(i=0;i<n;i++)for(j=0;j<n;j++)TT[j][i]=L[i][j];}
    }
    PERF=0; long long fs=fullscore(); PERF=1; printf("n=%d r=%d cur=%lld best=%lld true=%lld\n",n,restart,cur,bestScore,fs);
    {char nm[64]; sprintf(nm,"sb_%d_%d.txt",n,restart); savebest(nm);};
    return 0;
}
