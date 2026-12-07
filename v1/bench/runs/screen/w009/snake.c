#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>
#define DX 7
#define DY 8
#define DZ 9
#define N 504
static int nb[N][6];
static unsigned char adj[N][N], dist[N][N];
static int path[N+8], m;
static unsigned char inpath[N];
static int cnt[N];
static unsigned long long rs = 88172645463325252ULL;
static inline unsigned rnd(void){ rs ^= rs<<13; rs ^= rs>>7; rs ^= rs<<17; return (unsigned)(rs>>11); }
static inline double rndf(void){ return (rnd() & 0xFFFFFF) / 16777216.0; }
static int id(int x,int y,int z){ return (x*DY+y)*DZ+z; }
static int cd(int a,int b,int n){ int d=abs(a-b); return d<n-d?d:n-d; }
static void addv(int v){ inpath[v]=1; for(int j=0;j<6;j++) cnt[nb[v][j]]++; }
static void delv(int v){ inpath[v]=0; for(int j=0;j<6;j++) cnt[nb[v][j]]--; }
static int Z;
static inline int zero(int v){ return !inpath[v] && cnt[v]==0; }
static void addz(int v){ int b=zero(v); for(int j=0;j<6;j++) b+=zero(nb[v][j]); addv(v); int a=0; for(int j=0;j<6;j++) a+=zero(nb[v][j]); Z+=a-b; }
static void delz(int v){ int b=0; for(int j=0;j<6;j++) b+=zero(nb[v][j]); delv(v); int a=zero(v); for(int j=0;j<6;j++) a+=zero(nb[v][j]); Z+=a-b; }
static int T_, Lmax, Lmin, nodes, budget, bestlen;
static int seg[64], bestseg[64];
static int dfs(int u,int depth){
    if(++nodes>budget) return 1;
    int ord[6]={0,1,2,3,4,5};
    for(int a=5;a>0;a--){ int b=rnd()%(a+1); int t=ord[a]; ord[a]=ord[b]; ord[b]=t; }
    for(int q=0;q<6;q++){
        int w=nb[u][ord[q]];
        if(inpath[w]) continue;
        if(T_>=0){
            if(adj[w][T_]){
                if(cnt[w]==2 && depth+1>=Lmin){
                    bestlen=depth+1; memcpy(bestseg,seg,depth*sizeof(int)); bestseg[depth]=w;
                    return 1;
                }
                continue;
            }
            if(cnt[w]!=1) continue;
            if(depth+dist[w][T_]>Lmax) continue;
        } else {
            if(cnt[w]!=1) continue;
            if(depth+1>bestlen){
                bestlen=depth+1; memcpy(bestseg,seg,depth*sizeof(int)); bestseg[depth]=w;
                if(bestlen>=Lmin) return 1;
            }
            if(depth+1>=Lmax) continue;
        }
        seg[depth]=w; addv(w);
        int r=dfs(w,depth+1);
        delv(w);
        if(r) return 1;
    }
    return 0;
}
static int check(void){
    static unsigned char seen[N]; memset(seen,0,sizeof seen);
    for(int i=0;i<m;i++){
        int v=path[i]; if(seen[v]) return 0; seen[v]=1;
    }
    for(int i=0;i<m;i++){
        int v=path[i]; if(i+1<m && !adj[v][path[i+1]]) return 0;
        int c=0; for(int j=0;j<6;j++) c+=seen[nb[v][j]];
        int want=(m==1)?0:((i==0||i==m-1)?1:2);
        if(c!=want) return 0;
    }
    return 1;
}
static void save(const char*fn){
    if(!check()){ fprintf(stderr,"CHECK FAILED\n"); exit(3); }
    FILE*f=fopen(fn,"w");
    for(int i=0;i<m;i++){ int v=path[i]; fprintf(f,"%d %d %d\n", v/(DY*DZ), (v/DZ)%DY, v%DZ); }
    fclose(f);
}
int main(int argc,char**argv){
    if(argc<11){ fprintf(stderr,"usage\n"); return 1; }
    rs ^= (unsigned long long)atoll(argv[1])*0x9E3779B97F4A7C15ULL; for(int i=0;i<20;i++) rnd();
    double secs=atof(argv[2]), T0=atof(argv[3]);
    const char*inf=argv[4], *outf=argv[5];
    int kmax=atoi(argv[6]); budget=atoi(argv[7]);
    double lam=atof(argv[9]), T1=atof(argv[10]);
    for(int x=0;x<DX;x++)for(int y=0;y<DY;y++)for(int z=0;z<DZ;z++){
        int v=id(x,y,z);
        nb[v][0]=id((x+1)%DX,y,z); nb[v][1]=id((x+DX-1)%DX,y,z);
        nb[v][2]=id(x,(y+1)%DY,z); nb[v][3]=id(x,(y+DY-1)%DY,z);
        nb[v][4]=id(x,y,(z+1)%DZ); nb[v][5]=id(x,y,(z+DZ-1)%DZ);
        for(int x2=0;x2<DX;x2++)for(int y2=0;y2<DY;y2++)for(int z2=0;z2<DZ;z2++){
            int d=cd(x,x2,DX)+cd(y,y2,DY)+cd(z,z2,DZ);
            dist[v][id(x2,y2,z2)]=d; adj[v][id(x2,y2,z2)]=(d==1);
        }
    }
    m=0;
    FILE*f=fopen(inf,"r");
    if(f){ int x,y,z; while(fscanf(f,"%d %d %d",&x,&y,&z)==3) path[m++]=id(x,y,z); fclose(f); }
    if(m==0){ path[0]=0; m=1; }
    if(!check()){ fprintf(stderr,"bad input\n"); return 2; }
    Z=N;
    for(int i=0;i<m;i++) addz(path[i]);
    int bestm=m; long long it=0, acc=0;
    clock_t t0=clock(); int old[64]; double T=T0;
    for(;;){
        if((it&1023)==0){
            double el=(double)(clock()-t0)/CLOCKS_PER_SEC;
            if(el>secs) break;
            T=T0*pow(T1/T0,el/secs);
        }
        it++;
        if(rnd()%64==0){ for(int a=0,b=m-1;a<b;a++,b--){int t=path[a];path[a]=path[b];path[b]=t;} }
        int k=2+rnd()%(kmax-1);
        int i=rnd()%m;
        int mid=(i+k<=m-1);
        int oldn= mid? k-1 : m-1-i;
        int Zold=Z;
        for(int j=0;j<oldn;j++){ old[j]=path[i+1+j]; delz(old[j]); }
        int r=rnd()%10;
        nodes=0;
        if(mid){
            T_=path[i+k]; Lmax=oldn+2; Lmin= r<3? oldn+1 : (r<8? oldn : oldn-1); if(Lmin<1) Lmin=1; bestlen=-1;
        } else {
            T_=-1; Lmax=oldn+3; Lmin= oldn-1+(int)(rnd()%5); if(Lmin<0) Lmin=0; bestlen=0;
        }
        dfs(path[i],0);
        int ok=0;
        if(bestlen>=0){
            for(int j=0;j<bestlen;j++) addz(bestseg[j]);
            double dE=(bestlen-oldn)+lam*(Z-Zold);
            if(dE>=0 || rndf()<exp(dE/T)) ok=1;
            else for(int j=bestlen-1;j>=0;j--) delz(bestseg[j]);
        }
        if(ok){
            if(mid) memmove(path+i+1+bestlen,path+i+k,(m-(i+k))*sizeof(int));
            for(int j=0;j<bestlen;j++) path[i+1+j]=bestseg[j];
            m+=bestlen-oldn; acc++;
            if(m>bestm){ bestm=m; save(outf); }
        } else { for(int j=0;j<oldn;j++) addz(old[j]); }
    }
    printf("iters %lld acc %lld final m %d best %d Z %d\n",it,acc,m,bestm,Z);
    save(argv[8]);
    return 0;
}
