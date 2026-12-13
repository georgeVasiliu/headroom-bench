#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <time.h>

static int NX,NY,NZ,NDIM,NV,DEG;
static int adj[600][6];
static inline int vid(int x,int y,int z){return (x*NY+y)*NZ+z;}

static uint64_t rngstate = 88172645463325252ULL;
static inline uint64_t rnd(){ rngstate^=rngstate<<13; rngstate^=rngstate>>7; rngstate^=rngstate<<17; return rngstate; }
static inline int rndint(int n){ return (int)(rnd()%(uint64_t)n); }

static int cnt[600], used[600];
static int path[600], tmp[600];
static int best[600], bestLen=0;

static int candidates(int e,int *out){
    int k=0;
    for(int i=0;i<DEG;i++){ int v=adj[e][i]; if(!used[v] && cnt[v]==1) out[k++]=v; }
    return k;
}
static void addv(int v,int *len,int *p){
    used[v]=1; p[(*len)++]=v;
    for(int i=0;i<DEG;i++) cnt[adj[v][i]]++;
}
static int grow(int *len,int *p,int mode){
    int cand[6],nxt[6];
    for(;;){
        int kc=candidates(p[*len-1],cand);
        int kt=candidates(p[0],cand+3);
        if(kc+kt==0) break;
        int side,c;
        if(kc==0) side=1; else if(kt==0) side=0; else side=(int)(rnd()&1);
        int *arr = side? (cand+3):cand;
        int k = side? kt:kc;
        if(mode==0){ c=arr[rndint(k)]; }
        else {
            int bestv=-1,bestk=99;
            for(int i=0;i<k;i++){
                int v=arr[i];
                used[v]=1; for(int j=0;j<DEG;j++) cnt[adj[v][j]]++;
                int kk=candidates(v,nxt);
                used[v]=0; for(int j=0;j<DEG;j++) cnt[adj[v][j]]--;
                if(kk<bestk || (kk==bestk && (rnd()&1))){ bestk=kk; bestv=v; }
            }
            c=bestv;
        }
        if(side==1){
            /* add at front */
            addv(c,len,p);
            int t=p[*len-1];
            for(int i=*len-1;i>0;i--) p[i]=p[i-1];
            p[0]=t;
        } else addv(c,len,p);
    }
    return *len;
}
static void rebuild(int len,int *p){
    memset(cnt,0,sizeof(cnt)); memset(used,0,sizeof(used));
    for(int i=0;i<len;i++) used[p[i]]=1;
    for(int i=0;i<len;i++){ int v=p[i]; for(int j=0;j<DEG;j++) cnt[adj[v][j]]++; }
}
static void savebest(int len,int *p){ if(len>bestLen){ bestLen=len; memcpy(best,p,len*sizeof(int)); } }

int main(int argc,char**argv){
    NX=atoi(argv[1]); NY=atoi(argv[2]); NZ=atoi(argv[3]); NDIM=atoi(argv[4]);
    double tlimit=atof(argv[5]); int mode=atoi(argv[6]);
    if(argc>7) rngstate ^= (uint64_t)atoll(argv[7])*0x9E3779B97F4A7C15ULL;
    rngstate ^= (uint64_t)time(NULL);
    NV=NX*NY*NZ;
    for(int x=0;x<NX;x++)for(int y=0;y<NY;y++)for(int z=0;z<NZ;z++){
        int v=vid(x,y,z),k=0;
        if(NX>1){ adj[v][k++]=vid((x+1)%NX,y,z); adj[v][k++]=vid((x+NX-1)%NX,y,z);}
        if(NY>1){ adj[v][k++]=vid(x,(y+1)%NY,z); adj[v][k++]=vid(x,(y+NY-1)%NY,z);}
        if(NDIM>2){ adj[v][k++]=vid(x,y,(z+1)%NZ); adj[v][k++]=vid(x,y,(z+NZ-1)%NZ);}
        DEG=k;
    }
    clock_t t0=clock();
    int len,p[600];
    /* phase 1: random restarts */
    int restarts=0;
    while((double)(clock()-t0)/CLOCKS_PER_SEC < tlimit*0.25){
        rebuild(0,tmp); len=0; addv(rndint(NV),&len,tmp); grow(&len,tmp,mode); restarts++;
        savebest(len,tmp);
    }
    memcpy(p,best,bestLen*sizeof(int)); len=bestLen; rebuild(len,p);
    /* phase 2: ILS keep-segment regrow */
    long long it=0; int stale=0;
    while((double)(clock()-t0)/CLOCKS_PER_SEC < tlimit){
        it++;
        /* choose segment to keep */
        int i,j;
        int r=rndint(100);
        if(r<60){ /* keep prefix */
            i=0; j=len-1-rndint(len/2+1);
            if(j<1) j=1;
        } else if(r<80){ /* keep suffix */
            i=rndint(len/2+1); j=len-1;
        } else { /* keep middle segment */
            i=rndint(len/2); j=len-1-rndint(len/2);
            if(j<i) { i=0;j=len-1; }
        }
        int k=j-i+1;
        memcpy(tmp,p+i,k*sizeof(int));
        rebuild(k,tmp);
        grow(&k,tmp,mode);
        if(k>=len){ memcpy(p,tmp,k*sizeof(int)); len=k; }
        if(k>bestLen){ savebest(k,tmp); stale=0; }
        else stale++;
        if(stale>200000){ /* re-seed from best */
            memcpy(p,best,bestLen*sizeof(int)); len=bestLen; rebuild(len,p); stale=0;
        }
    }
    fprintf(stderr,"restarts %d iters %lld best %d\n",restarts,it,bestLen);
    printf("%d\n",bestLen);
    for(int i=0;i<bestLen;i++){
        int v=best[i]; int z=v%NZ; int y=(v/NZ)%NY; int x=v/(NZ*NY);
        printf("%d %d %d\n",x,y,z);
    }
    return 0;
}
