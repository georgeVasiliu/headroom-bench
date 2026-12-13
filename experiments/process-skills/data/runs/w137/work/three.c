#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#define N 650
static int C[N][N];
static int x[N], g[N];
long long E;
static void buildC(void){
    static int divs[N+1][32]; static int nd[N+1];
    for(int m=1;m<=N;m++) nd[m]=0;
    for(int d=1;d<=N;d++) for(int m=d;m<=N;m+=d) divs[m][nd[m]++]=d;
    for(int i=0;i<N;i++)for(int j=0;j<N;j++){
        int a=i+1,b=j+1,ga=a,gb=b;
        while(gb){int t=ga%gb;ga=gb;gb=t;}
        int s=0;
        for(int k=0;k<nd[ga];k++){int d=divs[ga][k]; s+= N/d - (a>b?a:b)/d + 1;}
        C[i][j]=s;
    }
}
static void recompute(void){
    E=0;
    for(int i=0;i<N;i++){ int s=0; for(int j=0;j<N;j++) s+=x[j]*C[j][i]; g[i]=s; }
    for(int i=0;i<N;i++) E += (long long)x[i]*g[i];
}
static void save(const char*out){
    FILE*f=fopen(out,"w"); for(int i=0;i<N;i++) fputc(x[i]==1?'+':'-',f); fputc('\n',f); fclose(f);
}
static void load(const char*in){
    FILE*f=fopen(in,"r"); int k=0,c;
    while((c=fgetc(f))!=EOF) if(c=='+'||c=='-'){ if(k<N) x[k++]=(c=='+')?1:-1; }
    fclose(f); if(k!=N){fprintf(stderr,"bad load\n");exit(1);} }
static inline void flip1(int j){ int k=-2*x[j]; x[j]=-x[j]; const int*row=C[j];
    for(int i=0;i<N;i++) g[i]+=k*row[i]; }
static void descend1(void){
    for(;;){ int bj=-1,bd=0;
        for(int j=0;j<N;j++){ int dE=-4*x[j]*g[j]+4*C[j][j]; if(dE<bd){bd=dE;bj=j;} }
        if(bj<0) return; flip1(bj); E+=bd; }
}
static int descend2(void){ /* returns number of pairs applied */
    int cnt=0;
    for(;;){ int bj=-1,bk=-1,bd=0;
        for(int j=0;j<N;j++){ int xj=x[j], gj=g[j], dj=4*C[j][j]-4*xj*gj; const int*row=C[j];
            for(int t=j+1;t<N;t++){ int d=dj+4*C[t][t]-4*x[t]*g[t]+8*xj*x[t]*row[t];
                if(d<bd){bd=d;bj=j;bk=t;} } }
        if(bj<0) return cnt;
        int kj=-2*x[bj], kk=-2*x[bk]; x[bj]=-x[bj]; x[bk]=-x[bk];
        const int*ra=C[bj]; const int*rb=C[bk];
        for(int i=0;i<N;i++) g[i]+=kj*ra[i]+kk*rb[i];
        E+=bd; descend1(); cnt++;
    }
}
int main(int argc,char**argv){
    int max3=atoi(argv[1]);
    buildC(); load(argv[2]); recompute(); descend1(); descend2();
    printf("after 1,2opt %lld\n",E); fflush(stdout); save(argv[3]);
    for(int it=0;it<max3;it++){
        int bi=-1,bj=-1,bk=-1,bd=0;
        for(int i=0;i<N;i++){
            int xi=x[i], di=4*C[i][i]-4*xi*g[i];
            for(int j=i+1;j<N;j++){
                int xj=x[j], dij=di+4*C[j][j]-4*xj*g[j]+8*xi*xj*C[i][j];

                const int*ri=C[i]; const int*rj=C[j];
                for(int k=j+1;k<N;k++){
                    int d=dij+4*C[k][k]-4*x[k]*g[k]+8*(xi*x[k]*ri[k]+xj*x[k]*rj[k]);
                    if(d<bd){bd=d;bi=i;bj=j;bk=k;} }
            }
        }
        if(bi<0){ printf("no improving triple\n"); break; }
        int ki=-2*x[bi], kj=-2*x[bj], kk=-2*x[bk];
        x[bi]=-x[bi]; x[bj]=-x[bj]; x[bk]=-x[bk];
        const int*ra=C[bi]; const int*rb=C[bj]; const int*rc=C[bk];
        for(int i=0;i<N;i++) g[i]+=ki*ra[i]+kj*rb[i]+kk*rc[i];
        E+=bd; descend1(); descend2();
        printf("3opt it%d E %lld\n",it,E); fflush(stdout); save(argv[3]);
    }
    printf("final %lld\n",E);
    return 0;
}
