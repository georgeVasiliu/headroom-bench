#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>
#define N 650
static int isp[N+1], plist[200], np=0, pidx[N+1];
static int s[200];        /* sign for each prime */
static int f[N+1];
static int w[N+1];
static int S[N+1];
static unsigned long long rs=88172645463325252ULL;
static inline unsigned long long rnd(void){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return rs;}
static void buildf(void){
    f[1]=1;
    for(int n=2;n<=N;n++){
        int p=0; for(int t=0;t<np && plist[t]*plist[t]<=n;t++) if(n%plist[t]==0){p=plist[t];break;}
        if(!p) p=n;
        int v=0,r=n; while(r%p==0){r/=p;v++;}
        int sp=(v&1)? s[pidx[p]] : 1;
        f[n]=sp*f[r];
    }
}
static long long evalE(void){
    buildf();
    int t=0; long long e=0;
    for(int m=1;m<=N;m++){ t+=f[m]; e+=(long long)w[m]*t*t; }
    return e;
}
int main(int argc,char**argv){
    double secs=(argc>1)?atof(argv[1]):10.0;
    int seed=(argc>2)?atoi(argv[2]):1;
    double T0=(argc>3)?atof(argv[3]):100.0;
    double T1=(argc>4)?atof(argv[4]):0.01;
    for(int i=2;i<=N;i++) isp[i]=1;
    for(int i=2;i*i<=N;i++) if(isp[i]) for(int j=i*i;j<=N;j+=i) isp[j]=0;
    for(int i=2;i<=N;i++) if(isp[i]){pidx[i]=np;plist[np++]=i;}
    for(int m=1;m<=N;m++) w[m]=N/m;
    rs^=(unsigned long long)seed*2654435761ULL+time(NULL);
    for(int i=0;i<64;i++) rnd();
    for(int i=0;i<np;i++) s[i]=(rnd()&1)?1:-1;
    long long E=evalE();
    static int bs[200]; memcpy(bs,s,sizeof(s));
    long long bestE=E;
    fprintf(stderr,"np=%d start E=%lld\n",np,E);
    clock_t c0=clock();
    long long it=0; double T=T0; double el=0;
    while(1){
        it++;
        if((it&4095)==0){
            el=(double)(clock()-c0)/CLOCKS_PER_SEC;
            if(el>secs) break;
            double fr=el/secs; if(fr>1)fr=1;
            T=T0*pow(T1/T0,fr);
        }
        int q=(int)(rnd()%np);
        s[q]=-s[q];
        long long E2=evalE();
        long long de=E2-E;
        int acc;
        if(de<=0) acc=1; else acc=((double)de<=T*(-log((((rnd()>>12)&4095)+0.5)/4096.0)));
        if(acc){ E=E2; if(E<bestE){bestE=E; memcpy(bs,s,sizeof(s));} }
        else s[q]=-s[q];
    }
    memcpy(s,bs,sizeof(s));
    E=evalE();
    fprintf(stderr,"iters=%lld best=%lld recheck=%lld\n",it,bestE,E);
    FILE*g=fopen("/work/mbest.txt","w");
    for(int m=1;m<=N;m++) fputc(f[m]==1?'+':'-',g);
    fputc('\n',g); fclose(g);
    g=fopen("/work/mbestval.txt","w"); fprintf(g,"%lld\n",bestE); fclose(g);
    return 0;
}
