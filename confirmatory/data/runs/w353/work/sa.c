#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>

#define N 20
static int L[N][N], inv[N][N];
static int pc[N][N];
static long total;

static inline int pcnt(int r1,int r2){
    int cnt=0;
    for(int s=0;s<N;s++){
        int t=L[r2][inv[r1][s]];
        if(t>s && L[r2][inv[r1][t]]==s) cnt++;
    }
    return cnt;
}
static void recompute(void){
    total=0;
    for(int i=0;i<N;i++) for(int j=0;j<N;j++) inv[i][L[i][j]]=j;
    for(int i=0;i<N;i++) for(int j=i+1;j<N;j++){ pc[i][j]=pcnt(i,j); total+=pc[i][j]; }
}
static void save(const char* fn){
    FILE*f=fopen(fn,"w");
    for(int i=0;i<N;i++){for(int j=0;j<N;j++){ if(j)fprintf(f," "); fprintf(f,"%d",L[i][j]);} fprintf(f,"\n");}
    fclose(f);
}
static unsigned long rngs=88172645463325252ULL;
static inline unsigned long xr(void){ rngs^=rngs<<13; rngs^=rngs>>7; rngs^=rngs<<17; return rngs; }
static inline int rnd(int n){ return (int)(xr()%(unsigned long)n); }
static inline double rndd(void){ return (xr()>>11)*(1.0/9007199254740992.0); }

// group D_10: 0..9 = r^k, 10..19 = r^k s
static int mul(int x,int y){
    int a,b,sa,sb;
    if(x<10){a=x;sa=0;}else{a=x-10;sa=1;}
    if(y<10){b=y;sb=0;}else{b=y-10;sb=1;}
    if(!sa&&!sb) return (a+b)%10;
    if(!sa&&sb) return 10+((a+b)%10);
    if(sa&&!sb) return 10+((a-b+10)%10);
    return (a-b+10)%10;
}
static void makeD10(void){
    for(int i=0;i<N;i++) for(int j=0;j<N;j++) L[i][j]=mul(i,j);
}
static void makeCyclic(void){
    for(int i=0;i<N;i++) for(int j=0;j<N;j++) L[i][j]=(i+j)%N;
}
static void makeRandomLatin(void){
    // random via greedy row-by-row with backtracking-lite
    int used[N][N]; memset(used,0,sizeof(used));
    for(int i=0;i<N;i++){
        for(int j=0;j<N;j++){
            int order[N]; for(int k=0;k<N;k++) order[k]=k;
            for(int k=N-1;k>0;k--){int r=rnd(k+1);int t=order[k];order[k]=order[r];order[r]=t;}
            int found=-1;
            for(int k=0;k<N;k++){ int s=order[k]; if(!used[j][s]){ found=s; break; } }
            if(found<0){ // fallback: restart
                i=N; break;
            }
            L[i][j]=found; used[j][found]=1;
        }
    }
}
int main(int argc,char**argv){
    int mode = argc>1?atoi(argv[1]):0;
    double T0 = argc>2?atof(argv[2]):1.0;
    double T1 = argc>3?atof(argv[3]):0.02;
    long iters = argc>4?atol(argv[4]):5000000;
    rngs ^= (unsigned long)time(NULL)*2654435761u + (unsigned long)(argc*7919);
    if(mode==0) makeD10();
    else if(mode==1) makeCyclic();
    else makeRandomLatin();
    recompute();
    long best=total;
    save("/work/best.txt");
    printf("start %ld\n",total);
    int cyc[N];
    for(long it=0; it<iters; it++){
        double T = T0*pow(T1/T0, (double)it/(double)iters);
        int r1=rnd(N), r2=rnd(N);
        if(r1==r2) continue;
        int c0=rnd(N);
        int k=0,cur=c0;
        do{ cyc[k++]=cur; cur=inv[r1][L[r2][cur]]; }while(cur!=c0 && k<N);
        long old=pc[r1<r2?r1:r2][r1<r2?r2:r1];
        for(int i=0;i<k;i++){int c=cyc[i]; int t=L[r1][c];L[r1][c]=L[r2][c];L[r2][c]=t;}
        for(int i=0;i<k;i++){int c=cyc[i]; inv[r1][L[r1][c]]=c; inv[r2][L[r2][c]]=c;}
        int nw=pcnt(r1,r2);
        long delta=nw-old;
        int acc = (delta>=0) || (rndd()<exp((double)delta/T));
        if(acc){
            total+=delta;
            pc[r1<r2?r1:r2][r1<r2?r2:r1]=nw;
            if(total>best){ best=total; save("/work/best.txt"); printf("it %ld best %ld\n",it,best); fflush(stdout);}
        } else {
            for(int i=0;i<k;i++){int c=cyc[i]; int t=L[r1][c];L[r1][c]=L[r2][c];L[r2][c]=t;}
            for(int i=0;i<k;i++){int c=cyc[i]; inv[r1][L[r1][c]]=c; inv[r2][L[r2][c]]=c;}
        }
    }
    printf("final best %ld\n",best);
    return 0;
}
