#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#define N 650
static int M[N+1][N+1];
static int Mii[N+1];
static signed char x[N+1];
static int g[N+1];
static int delta[N+1];
static long long E;
static void build_M(void){
    memset(M,0,sizeof(M));
    for(int d=1;d<=N;d++){ int L=N/d;
        for(int a=1;a<=L;a++)for(int b=a;b<=L;b++){
            int i=a*d,j=b*d; int v=(a==b)?(L-a+1):(L-b+1);
            M[i][j]+=v; if(i!=j) M[j][i]+=v;
        }}
    for(int i=1;i<=N;i++) Mii[i]=M[i][i];
}
static void compute_g(void){
    for(int i=1;i<=N;i++){ int s=0; const int*row=M[i]; for(int j=1;j<=N;j++) s+=row[j]*x[j]; g[i]=s; }
    E=0; for(int i=1;i<=N;i++) E+=(long long)x[i]*g[i];
    for(int i=1;i<=N;i++) delta[i]=-4*x[i]*g[i]+4*Mii[i];
}
static inline void flip(int i){
    int xi=x[i]; E+=delta[i];
    const int*row=M[i]; int d2=-2*xi;
    for(int j=1;j<=N;j++) g[j]+=d2*row[j];
    x[i]=-xi;
    for(int j=1;j<=N;j++) delta[j]=-4*x[j]*g[j]+4*Mii[j];
}
static void save(const char*fn){ FILE*f=fopen(fn,"w"); for(int i=1;i<=N;i++) fputc(x[i]>0?'+':'-',f); fputc('\n',f); fclose(f); }
static void load(const char*fn){
    FILE*f=fopen(fn,"r"); int c,k=0;
    while((c=fgetc(f))!=EOF && k<N){ if(c=='+'){x[++k]=1;} else if(c=='-'){x[++k]=-1;} }
    fclose(f); if(k!=N){ fprintf(stderr,"load fail %d\n",k); exit(1);} }
int main(int argc,char**argv){
    const char*in=argv[1]; const char*out=argv[2];
    build_M(); load(in); compute_g();
    fprintf(stderr,"loaded E=%lld\n",E);
    int improved=1;
    while(improved){ improved=0;
        for(int i=1;i<=N;i++) if(delta[i]<0){ flip(i); improved=1; }
    }
    fprintf(stderr,"after 1flip E=%lld\n",E);
    long long nmoves=0;
    while(1){
        int bi=0,bj=0,bestv=0;
        for(int i=1;i<=N;i++){
            const int*row=M[i]; int di=delta[i]; int xi=x[i];
            for(int j=i+1;j<=N;j++){
                int v = di+delta[j]+8*xi*x[j]*row[j];
                if(v<bestv){ bestv=v; bi=i; bj=j; }
            }
        }
        if(!bi) break;
        flip(bi); flip(bj); nmoves++;
        improved=1;
        while(improved){ improved=0;
            for(int i=1;i<=N;i++) if(delta[i]<0){ flip(i); improved=1; }
        }
    }
    fprintf(stderr,"after 2flip E=%lld pairmoves=%lld\n",E,nmoves);
    save(out);
    return 0;
}
