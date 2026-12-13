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
static int ndv[N+1];
struct ent{int k,b,me,cnt;};
static struct ent E0[N+1][MAXDIV];
static unsigned long long rs=88172645463325252ULL;
static inline unsigned long long rnd(void){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return rs;}
static int xbak[N+1];
static long long bestE;
static void savebest(void){
    FILE*f=fopen("/work/best.txt","w");
    for(int i=1;i<=N;i++) fputc(xbak[i]==1?'+':'-',f);
    fputc('\n',f); fclose(f);
    f=fopen("/work/bestval.txt","w"); fprintf(f,"%lld\n",bestE); fclose(f);
}
static long long fullE(void){
    long long e=0;
    for(int d=1;d<=N;d++){int b=off[d];for(int i=1;i<=M[d];i++) e+=(long long)S[b+i]*S[b+i];}
    return e;
}
static void setup(void){
    off[1]=0;
    for(int d=1;d<=N;d++){M[d]=N/d; if(d>1) off[d]=off[d-1]+M[d-1]+1;}
    for(int j=1;j<=N;j++) ndv[j]=0;
    for(int d=1;d<=N;d++) for(int i=d;i<=N;i+=d){
        int j=i,k=j/d,b=off[d];
        E0[j][ndv[j]].k=k; E0[j][ndv[j]].b=b; E0[j][ndv[j]].me=M[d]; E0[j][ndv[j]].cnt=M[d]-k+1;
        ndv[j]++;
    }
    for(int d=1;d<=N;d++){int b=off[d];int t=0;int p=0;
        for(int i=1;i<=M[d];i++){t+=x[i*d];S[b+i]=t;p+=t;P[b+i]=p;}
        P[b]=0;}
}
static inline long long delta_of(int j,int dx){
    long long de=0; int nd=ndv[j];
    for(int q=0;q<nd;q++){
        int b=E0[j][q].b,me=E0[j][q].me,k=E0[j][q].k;
        de += 2LL*dx*(P[b+me]-P[b+k-1]) + 4LL*E0[j][q].cnt;
    }
    return de;
}
static inline void apply(int j,int dx){
    int nd=ndv[j];
    for(int q=0;q<nd;q++){
        int b=E0[j][q].b,me=E0[j][q].me,k=E0[j][q].k;
        for(int t=k;t<=me;t++){S[b+t]+=dx;P[b+t]+=dx*(t-k+1);}
    }
    x[j]+=dx;
}
static double neglog[4096];
int main(int argc,char**argv){
    double secs=(argc>1)?atof(argv[1]):10.0;
    int mode=(argc>2)?atoi(argv[2]):0;
    int seed=(argc>3)?atoi(argv[3]):1;
    double T0=(argc>4)?atof(argv[4]):300.0;
    double T1=(argc>5)?atof(argv[5]):0.05;
    int histlen=(argc>6)?atoi(argv[6]):5000;
    rs^=(unsigned long long)seed*2654435761ULL+time(NULL);
    for(int i=0;i<64;i++) rnd();
    for(int i=0;i<4096;i++) neglog[i]=-log((i+0.5)/4096.0);
    /* start: load best.txt if present */
    FILE*g=fopen("/work/best.txt","r");
    if(g){int c,i=1;while((c=fgetc(g))!=EOF&&i<=N){if(c=='+')x[i++]=1;else if(c=='-')x[i++]=-1;}
        fclose(g); if(i!=N+1) for(int t=1;t<=N;t++) x[t]=(rnd()&1)?1:-1;}
    else for(int t=1;t<=N;t++) x[t]=(rnd()&1)?1:-1;
    setup();
    long long E=fullE();
    bestE=E; memcpy(xbak,x,sizeof(x));
    fprintf(stderr,"start E=%lld\n",bestE);
    clock_t c0=clock();
    if(mode==0){
        /* SA */
        long long it=0; double T=T0; double el=0;
        while(1){
            it++;
            if((it&8191)==0){
                el=(double)(clock()-c0)/CLOCKS_PER_SEC;
                if(el>secs) break;
                double fr=el/secs; if(fr>1)fr=1;
                T=T0*pow(T1/T0,fr);
            }
            int j=1+(int)(rnd()%N);
            int dx=-2*x[j];
            long long de=delta_of(j,dx);
            int acc;
            if(de<=0) acc=1;
            else acc = (de <= T*neglog[(rnd()>>52)&4095]);
            if(acc){
                apply(j,dx); E+=de;
                if(E<bestE){bestE=E;memcpy(xbak,x,sizeof(x));savebest();}
            }
        }
    } else {
        /* LAHC */
        long long *hist=malloc(sizeof(long long)*histlen);
        for(int i=0;i<histlen;i++) hist[i]=E;
        long long it=0; int pos=0;
        while(1){
            it++;
            if((it&8191)==0){
                if((double)(clock()-c0)/CLOCKS_PER_SEC>secs) break;
            }
            int j=1+(int)(rnd()%N);
            int dx=-2*x[j];
            long long de=delta_of(j,dx);
            long long newE=E+de;
            if(newE<=hist[pos] || newE<=E){
                apply(j,dx); E=newE;
                if(E<bestE){bestE=E;memcpy(xbak,x,sizeof(x));savebest();}
            }
            hist[pos]=E; pos++; if(pos==histlen)pos=0;
        }
    }
    long long E2=fullE();
    fprintf(stderr,"end E=%lld (driftcheck %lld) best=%lld\n",E,E2,bestE);
    memcpy(xbak,x,sizeof(x)); if(E2<bestE){bestE=E2;savebest();}
    return 0;
}
