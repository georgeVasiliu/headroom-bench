#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>
/* torus Z_m^2 pattern-free search: no q, q+d, q+3d all in T, d != 0 */
static unsigned long long rs=12345678901234567ULL;
static inline unsigned long long xr(){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return rs;}
static inline double rnd(){return (xr()>>11)*(1.0/9007199254740992.0);}
static int M;
static int nv;
static int e0[40000],e1[40000],e2[40000],ne;
static int incStart[40000],incList[120000];
static char in[40000],cnt[40000];
static int viol,sz;
static char bestIn[40000];static int bestSz=0;
static void build(){
    nv=M*M;ne=0;
    for(int qx=0;qx<M;qx++)for(int qy=0;qy<M;qy++)
    for(int wx=-(M-1);wx<=M-1;wx++)for(int wy=-(M-1);wy<=M-1;wy++){
        if(wx==0&&wy==0)continue;
        int ax=((qx+wx)%M+M)%M, ay=((qy+wy)%M+M)%M;
        int bx=((qx+3*wx)%M+M)%M, by=((qy+3*wy)%M+M)%M;
        e0[ne]=qx*M+qy;e1[ne]=ax*M+ay;e2[ne]=bx*M+by;ne++;
    }
    // dedupe by sorting triples
    // simple: mark duplicates using sort of packed keys
    // pack each triple into 64-bit with sorted vertex ids
    static unsigned long long keys[40000];
    for(int i=0;i<ne;i++){
        int a=e0[i],b=e1[i],c=e2[i];
        int t;
        if(a>b){t=a;a=b;b=t;} if(b>c){t=b;b=c;c=t;} if(a>b){t=a;a=b;b=t;}
        keys[i]=((unsigned long long)a<<42)|((unsigned long long)b<<21)|(unsigned long long)c;
    }
    // sort keys
    int cmp(const void*x,const void*y){unsigned long long p=*(unsigned long long*)x,q=*(unsigned long long*)y;return p<q?-1:(p>q?1:0);}
    qsort(keys,ne,8,cmp);
    int k=0;
    for(int i=0;i<ne;i++){
        if(i>0&&keys[i]==keys[i-1])continue;
        int a=keys[i]>>42, b=(keys[i]>>21)&((1<<21)-1), c=keys[i]&((1<<21)-1);
        e0[k]=a;e1[k]=b;e2[k]=c;k++;
    }
    ne=k;
    static int deg[40000];
    memset(deg,0,sizeof(int)*nv);
    for(int i=0;i<ne;i++){deg[e0[i]]++;deg[e1[i]]++;deg[e2[i]]++;}
    incStart[0]=0;for(int v=0;v<nv;v++)incStart[v+1]=incStart[v]+deg[v];
    static int pos[40000];for(int v=0;v<nv;v++)pos[v]=incStart[v];
    for(int i=0;i<ne;i++){incList[pos[e0[i]]++]=i;incList[pos[e1[i]]++]=i;incList[pos[e2[i]]++]=i;}
}
static inline int conf2(int v){int c=0;for(int k=incStart[v];k<incStart[v+1];k++)if(cnt[incList[k]]==2)c++;return c;}
static inline int conf3(int v){int c=0;for(int k=incStart[v];k<incStart[v+1];k++)if(cnt[incList[k]]==3)c++;return c;}
static inline void addV(int v){viol+=conf2(v);sz++;for(int k=incStart[v];k<incStart[v+1];k++)cnt[incList[k]]++;in[v]=1;}
static inline void remV(int v){viol-=conf3(v);sz--;for(int k=incStart[v];k<incStart[v+1];k++)cnt[incList[k]]--;in[v]=0;}
static void clearAll(){memset(in,0,sizeof(char)*nv);memset(cnt,0,sizeof(char)*ne);viol=0;sz=0;}
int main(int argc,char**argv){
    M=atoi(argv[1]);
    double tlim=atof(argv[2]);
    rs^=(unsigned long long)M*0x9E3779B97F4A7C15ULL;
    build();
    printf("m=%d nv=%d ne=%d\n",M,nv,ne);
    clock_t t0=clock();
    double W=3.0,T=0.35;
    long it=0;
    while(1){
        if((it&1023)==0){if((double)(clock()-t0)/CLOCKS_PER_SEC>tlim)break;}
        it++;
        int v=xr()%nv;
        int dv,dsz;
        if(in[v]){dv=-conf3(v);dsz=-1;}else{dv=conf2(v);dsz=1;}
        double dF=dsz-W*dv;
        if(dF>=0||rnd()<exp(dF/T)){
            if(in[v])remV(v);else addV(v);
            if(viol==0&&sz>bestSz){bestSz=sz;memcpy(bestIn,in,nv);}
        }
        if(viol==0)W*=0.999;else W*=1.001;
        if(W<1.5)W=1.5;if(W>40)W=40;
        if((it%2000000)==0){clearAll();memcpy(in,bestIn,nv);sz=bestSz;for(int v=0;v<nv;v++)if(in[v])for(int k=incStart[v];k<incStart[v+1];k++)cnt[incList[k]]++;viol=0;}
    }
    printf("m=%d best %d / %d (density %.3f) iters %ld\n",M,bestSz,nv,(double)bestSz/nv,it);
    // write lifted grid seed
    char fn[64];sprintf(fn,"seed_%d.txt",M);
    FILE*f=fopen(fn,"w");
    for(int x=0;x<23;x++)for(int y=0;y<23;y++) if(bestIn[(x%M)*M+(y%M)]) fprintf(f,"%d %d\n",x,y);
    fclose(f);
    return 0;
}
