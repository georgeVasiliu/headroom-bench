#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>
#define N 650
static int C[N+1][N+1];
static int xx[N+1];
static long long g[N+1];
static long long dl[N+1];
static long long Etot;
static unsigned long long rs=88172645463325252ULL;
static inline unsigned long long rnd(){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return rs;}
static inline double rndd(){return (rnd()>>11)*(1.0/9007199254740992.0);}
static long long bestE;
static int bestx[N+1];
FILE *fout;
static void save(){
    fout=fopen("best.txt","w");
    for(int i=1;i<=N;i++) fputc(bestx[i]>0?'+':'-',fout);
    fputc('\n',fout); fclose(fout);
}
static void init_rec(){
    // recompute g, dl, Etot from xx
    for(int i=1;i<=N;i++){ long long s=0; for(int j=1;j<=N;j++) s+=(long long)C[i][j]*xx[j]; g[i]=s; }
    Etot=0;
    for(int i=1;i<=N;i++){ dl[i]=-4LL*xx[i]*g[i]; Etot+= (long long)xx[i]*g[i]; }
}
static inline void flip(int i){
    int xo=xx[i];
    Etot+=dl[i];
    xx[i]=-xo;
    // g_j += C[j][i]*(xnew-xold) = C[j][i]*(-2*xo)
    for(int j=1;j<=N;j++) g[j]+= (long long)C[j][i]*(-2*xo);
    for(int j=1;j<=N;j++) dl[j]=-4LL*xx[j]*g[j];
}
static void setpat(const char*s){
    for(int i=1;i<=N;i++) xx[i]=(s[i-1]=='+')?1:-1;
    init_rec();
    if(Etot<bestE){bestE=Etot;for(int i=1;i<=N;i++)bestx[i]=xx[i];save();}
}
static void record(){
    if(Etot<bestE){bestE=Etot;for(int i=1;i<=N;i++)bestx[i]=xx[i];save();
      fprintf(stderr,"E=%lld\n",bestE);}
}
int main(int argc,char**argv){
    // build C
    for(int d=1;d<=N;d++){
        int M=N/d;
        for(int k=1;k<=M;k++) for(int l=1;l<=M;l++){
            int mx = k>l?k:l;
            C[k*d][l*d]+= M-mx+1;
        }
    }
    bestE=1LL<<60;
    if(argc>1){ // read pattern from file
        FILE*f=fopen(argv[1],"r"); char buf[4096]; int n=0;
        int c;
        while((c=fgetc(f))!=EOF){ if(c=='+'||c=='-') buf[n++]=c; if(n>=N)break;}
        fclose(f); buf[n]=0; setpat(buf);
    }
    unsigned long long seedv = argc>2? strtoull(argv[2],0,10):12345;
    rs=88172645463325252ULL ^ (seedv*2654435761ULL+1);
    long long iters = argc>3? atoll(argv[3]):2000000;
    double Ts= argc>4? atof(argv[4]):60.0;
    double Te= argc>5? atof(argv[5]):1.0;
    double T;
    // random init
    for(int i=1;i<=N;i++) xx[i]= (rnd()&1)?1:-1;
    init_rec(); record();
    // SA
    for(long long it=0; it<iters; it++){
        T = Ts*pow(Te/Ts, (double)it/(double)iters);
        int i = 1 + (int)(rnd()%N);
        long long dd=dl[i];
        if(dd<=0 || rndd() < exp(-(double)dd/T)) { flip(i); record(); }
    }
    // greedy descent
    int improved=1;
    while(improved){
        improved=0;
        for(int i=1;i<=N;i++){
            if(dl[i]<0){ flip(i); improved=1; record(); }
        }
    }
    // try small perturbations + greedy (basin hopping)
    long long rounds = argc>6? atoll(argv[6]):200;
    for(long long r=0;r<rounds;r++){
        // restore best
        for(int i=1;i<=N;i++) xx[i]=bestx[i];
        init_rec();
        int k = 2 + (int)(rnd()%6);
        for(int t=0;t<k;t++){ // random flips with possible small acceptance
            int i=1+(int)(rnd()%N); flip(i);
        }
        // greedy
        int imp=1;
        while(imp){ imp=0;
            for(int i=1;i<=N;i++) if(dl[i]<0){ flip(i); imp=1; }
        }
        record();
    }
    printf("BEST %lld\n",bestE);
    // print pattern
    for(int i=1;i<=N;i++) putchar(bestx[i]>0?'+':'-');
    putchar('\n');
    return 0;
}
