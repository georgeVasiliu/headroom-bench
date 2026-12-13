#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>
#define N 650
#define MAXDIV 32
static int x[N+1],M[N+1],off[N+2];
static int S[5200];
static int P[5200];
static int xb[N+1];  /* current */
static int xg[N+1];  /* global best */
static int ndv[N+1];
struct ent{int d,k,b,me,cnt;};
static struct ent E0[N+1][MAXDIV];
static unsigned long long rs=88172645463325252ULL;
static inline unsigned long long rnd(void){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return rs;}
static double neglog[4096];
static long long gbestE;
static char *outfile;

static void rebuild(void){
    for(int d=1;d<=N;d++){int b=off[d];int t=0;int p=0;
        for(int i=1;i<=M[d];i++){t+=xb[i*d];S[b+i]=t;p+=t;P[b+i]=p;}
        P[b]=0;}
}
static long long curE(void){
    long long e=0;
    for(int d=1;d<=N;d++){int b=off[d];for(int i=1;i<=M[d];i++){int v=S[b+i];e+=(long long)v*v;}}
    return e;
}
static void savebest(void){
    FILE*f=fopen(outfile,"w");
    for(int i=1;i<=N;i++) fputc(xg[i]==1?'+':'-',f);
    fputc('\n',f); fclose(f);
}
static void setup(void){
    off[1]=0;
    for(int d=1;d<=N;d++){M[d]=N/d; if(d>1) off[d]=off[d-1]+M[d-1]+1;}
    for(int j=1;j<=N;j++) ndv[j]=0;
    for(int d=1;d<=N;d++) for(int i=d;i<=N;i+=d){
        int j=i,k=j/d,b=off[d];
        E0[j][ndv[j]].d=d; E0[j][ndv[j]].k=k; E0[j][ndv[j]].b=b;
        E0[j][ndv[j]].me=M[d]; E0[j][ndv[j]].cnt=M[d]-k+1;
        ndv[j]++;
    }
}
/* single flip on current arrays */
static inline long long d1(int j,int dx){
    long long de=0; int nd=ndv[j];
    for(int q=0;q<nd;q++){struct ent*e=&E0[j][q];
        de += 2LL*dx*(P[e->b+e->me]-P[e->b+e->k-1]) + 4LL*e->cnt;}
    return de;
}
static inline void a1(int j,int dx){
    int nd=ndv[j];
    for(int q=0;q<nd;q++){struct ent*e=&E0[j][q];
        for(int t=e->k;t<=e->me;t++){S[e->b+t]+=dx;P[e->b+t]+=dx*(t-e->k+1);}}
    xb[j]+=dx;
}
/* pair flip */
static int ja,jb,dxa,dxb_;
static long long dpair(void){
    long long de=0;
    int ia=0,ib=0;
    while(ia<ndv[ja]||ib<ndv[jb]){
        int da= (ia<ndv[ja])? E0[ja][ia].d : 100000;
        int db= (ib<ndv[jb])? E0[jb][ib].d : 100000;
        if(da<db){struct ent*e=&E0[ja][ia];
            de += 2LL*dxa*(P[e->b+e->me]-P[e->b+e->k-1]) + 4LL*e->cnt; ia++;}
        else if(db<da){struct ent*e=&E0[jb][ib];
            de += 2LL*dxb_*(P[e->b+e->me]-P[e->b+e->k-1]) + 4LL*e->cnt; ib++;}
        else {struct ent*e=&E0[ja][ia]; struct ent*f=&E0[jb][ib];
            de += 2LL*dxa*(P[e->b+e->me]-P[e->b+e->k-1]) + 4LL*e->cnt;
            de += 2LL*dxb_*(P[f->b+f->me]-P[f->b+f->k-1]) + 4LL*f->cnt;
            /* cross term on overlap range [max(k1,k2), M] other */
            int k=(e->k>f->k)?e->k:f->k; int me=e->me;
            de += 2LL*dxa*dxb_*(me-k+1);
            ia++;ib++;}
    }
    return de;
}
static void apair(void){
    int ia=0,ib=0;
    while(ia<ndv[ja]||ib<ndv[jb]){
        int da=(ia<ndv[ja])?E0[ja][ia].d:100000;
        int db=(ib<ndv[jb])?E0[jb][ib].d:100000;
        if(da<db){struct ent*e=&E0[ja][ia];
            for(int t=e->k;t<=e->me;t++){S[e->b+t]+=dxa;P[e->b+t]+=dxa*(t-e->k+1);} ia++;}
        else if(db<da){struct ent*e=&E0[jb][ib];
            for(int t=e->k;t<=e->me;t++){S[e->b+t]+=dxb_;P[e->b+t]+=dxb_*(t-e->k+1);} ib++;}
        else {struct ent*e=&E0[ja][ia];struct ent*f=&E0[jb][ib];
            if(e->k<f->k){
                for(int t=e->k;t<=e->me;t++){S[e->b+t]+=dxa;P[e->b+t]+=dxa*(t-e->k+1);}
                for(int t=f->k;t<=f->me;t++){S[f->b+t]+=dxb_;P[f->b+t]+=dxb_*(t-f->k+1);}
            } else {
                for(int t=f->k;t<=f->me;t++){S[f->b+t]+=dxb_;P[f->b+t]+=dxb_*(t-f->k+1);}
                for(int t=e->k;t<=e->me;t++){S[e->b+t]+=dxa;P[e->b+t]+=dxa*(t-e->k+1);}
            }
            ia++;ib++;}
    }
    xb[ja]+=dxa; xb[jb]+=dxb_;
}
int main(int argc,char**argv){
    double secs=(argc>1)?atof(argv[1]):10.0;
    int seed=(argc>2)?atoi(argv[2]):1;
    char*startf=(argc>3)?argv[3]:NULL;
    outfile=(argc>4)?argv[4]:"/work/best.txt";
    double T0=(argc>5)?atof(argv[5]):300.0;
    double T1=(argc>6)?atof(argv[6]):0.05;
    double cyc=(argc>7)?atof(argv[7]):1.0;     /* seconds per cycle */
    int maxr=(argc>8)?atoi(argv[8]):8;
    int p2pct=(argc>9)?atoi(argv[9]):50;
    int padj=(argc>10)?atoi(argv[10]):25;
    rs^=(unsigned long long)seed*2654435761ULL+time(NULL);
    for(int i=0;i<64;i++) rnd();
    for(int i=0;i<4096;i++) neglog[i]=-log((i+0.5)/4096.0);
    setup();
    /* init */
    int have=0;
    if(startf){FILE*g=fopen(startf,"r"); if(g){int c,i=1;
        while((c=fgetc(g))!=EOF&&i<=N){if(c=='+')xb[i++]=1;else if(c=='-')xb[i++]=-1;}
        fclose(g); if(i==N+1) have=1;}}
    if(!have) for(int i=1;i<=N;i++) xb[i]=(rnd()&1)?1:-1;
    memcpy(xg,xb,sizeof(xb));
    rebuild(); gbestE=curE(); savebest();
    fprintf(stderr,"start E=%lld\n",gbestE);
    clock_t c0=clock();
    double T=T0;
    int cycle=0;
    while(1){
        double now=(double)(clock()-c0)/CLOCKS_PER_SEC;
        if(now>secs) break;
        /* start of cycle: set current to global best, perturb (except cycle 0 keeps start) */
        if(cycle>0){
            memcpy(xb,xg,sizeof(xb));
            int r=1+(int)(rnd()%(unsigned)maxr);
            for(int t=0;t<r;t++){int j=1+(int)(rnd()%N); xb[j]=-xb[j];}
        }
        rebuild();
        long long E=curE();
        double cycstart=now;
        long long it=0;
        while(1){
            it++;
            if((it&1023)==0){
                double el=(double)(clock()-c0)/CLOCKS_PER_SEC;
                if(el>secs) break;
                double fr=(el-cycstart)/cyc; if(fr>1){fr=1;}
                T=T0*pow(T1/T0,fr);
                if(el-cycstart>cyc) break;
            }
            int j=1+(int)(rnd()%N);
            int mv=(int)(rnd()%100);
            if(mv<padj){
                int t=1+(int)(rnd()%325); j=2*t-1; if(j>=N) j=N-1;
                int j2=j+1;
                ja=j; jb=j2; dxa=-2*xb[j]; dxb_=-2*xb[j2];
                long long de=dpair();
                long long nE=E+de;
                int acc = (de<=0) || ((double)de <= T*neglog[(rnd()>>52)&4095]);
                if(acc){ apair(); E=nE; }
            } else if(mv<padj+p2pct){
                int j2=1+(int)(rnd()%N);
                if(j2==j) continue;
                ja=j; jb=j2; dxa=-2*xb[j]; dxb_=-2*xb[j2];
                long long de=dpair();
                long long nE=E+de;
                int acc = (de<=0) || ((double)de <= T*neglog[(rnd()>>52)&4095]);
                if(acc){ apair(); E=nE; }
            } else {
                int dx=-2*xb[j];
                long long de=d1(j,dx);
                int acc = (de<=0) || ((double)de <= T*neglog[(rnd()>>52)&4095]);
                if(acc){ a1(j,dx); E+=de; }
            }
            if(E<gbestE){
                gbestE=E; memcpy(xg,xb,sizeof(xb)); savebest();
            }
        }
        cycle++;
    }
    long long E2=curE();
    fprintf(stderr,"cycles=%d gbest=%lld cur=%lld\n",cycle,gbestE,E2);
    return 0;
}
