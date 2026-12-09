#include <bits/stdc++.h>
using namespace std;
static const int POOL=1600;
static const int SMAX=2*POOL+5;
static const int PMAX=POOL*POOL+5;
static int sumc[SMAX], prodc[PMAX];
static int sdelta[SMAX], pdelta[PMAX];
static int stouch[512], ptouch[512]; static int nst=0,npt=0;
int cs=0,cp=0;
int nA=0; int A[128];
inline void bumpS(int k,int d){ if(sdelta[k]==0) stouch[nst++]=k; sdelta[k]+=d; }
inline void bumpP(int k,int d){ if(pdelta[k]==0) ptouch[npt++]=k; pdelta[k]+=d; }
inline void clearTmp(){ for(int i=0;i<nst;i++) sdelta[stouch[i]]=0; nst=0; for(int i=0;i<npt;i++) pdelta[ptouch[i]]=0; npt=0; }
inline void applyTmp(){
    for(int i=0;i<nst;i++){int k=stouch[i],o=sumc[k],nw=o+sdelta[k]; if(o>0&&nw==0)cs--; else if(o==0&&nw>0)cs++; sumc[k]=nw;}
    for(int i=0;i<npt;i++){int k=ptouch[i],o=prodc[k],nw=o+pdelta[k]; if(o>0&&nw==0)cp--; else if(o==0&&nw>0)cp++; prodc[k]=nw;}
    clearTmp();
}
void setup(const vector<int>&S){
    memset(sumc,0,sizeof(sumc)); memset(prodc,0,sizeof(prodc));
    memset(sdelta,0,sizeof(sdelta)); memset(pdelta,0,sizeof(pdelta)); nst=npt=0;
    nA=0; cs=cp=0;
    for(int v:S){ for(int i=0;i<nA;i++){int y=A[i]; bumpS(v+y,1); bumpP(v*y,1);} bumpS(v+v,1); bumpP(v*v,1); applyTmp(); A[nA++]=v; }
}
inline void doAdd(int v){ for(int i=0;i<nA;i++){int y=A[i]; bumpS(v+y,1); bumpP(v*y,1);} bumpS(v+v,1); bumpP(v*v,1); applyTmp(); A[nA++]=v; }
inline void doRemove(int idx){ int a=A[idx]; for(int i=0;i<nA;i++){int y=A[i]; bumpS(a+y,-1); bumpP(a*y,-1);} applyTmp(); A[idx]=A[--nA]; }
int main(int argc,char**argv){
    double TL=atof(argv[1]); const char*outf=argv[2]; const char*startf=argv[3]; unsigned seed=atoi(argv[4]);
    vector<int> POOLV; for(int i=5;i<argc;i++){ ifstream pf(argv[i]); int x; while(pf>>x) POOLV.push_back(x);} 
    sort(POOLV.begin(),POOLV.end()); POOLV.erase(unique(POOLV.begin(),POOLV.end()),POOLV.end());
    mt19937 rng(seed);
    vector<int> S; { ifstream f(startf); int x; while(f>>x) S.push_back(x); }
    setup(S);
    int bestf=cs+cp; vector<int> bestA(A,A+nA);
    fprintf(stderr,"start %d pool %d\n",bestf,(int)POOLV.size());
    clock_t t0=clock(); long long it=0;
    while((double)(clock()-t0)/CLOCKS_PER_SEC<TL){
        it++;
        int k=2+rng()%5;
        for(int t=0;t<k;t++) doRemove(rng()%nA);
        for(int t=0;t<k;t++){
            int bv=-1,bf=1<<30;
            for(int v:POOLV){
                bool inA=false; for(int i=0;i<nA;i++) if(A[i]==v){inA=true;break;} if(inA) continue;
                int b0s=cs,b0p=cp;
                for(int i=0;i<nA;i++){int y=A[i]; bumpS(v+y,1); bumpP(v*y,1);} bumpS(v+v,1); bumpP(v*v,1);
                int dS=0,dP=0;
                for(int i=0;i<nst;i++){int kk=stouch[i],o=sumc[kk],nw=o+sdelta[kk]; if(o>0&&nw==0)dS--; else if(o==0&&nw>0)dS++;}
                for(int i=0;i<npt;i++){int kk=ptouch[i],o=prodc[kk],nw=o+pdelta[kk]; if(o>0&&nw==0)dP--; else if(o==0&&nw>0)dP++;}
                clearTmp();
                if(b0s+b0p+dS+dP<bf){bf=b0s+b0p+dS+dP;bv=v;}
            }
            doAdd(bv);
        }
        if(cs+cp<bestf){bestf=cs+cp;bestA.assign(A,A+nA); vector<int> s(bestA); sort(s.begin(),s.end());
            ofstream g(outf); for(int x:s) g<<x<<"\n"; g.close(); fprintf(stderr,"best %d s=%d p=%d it=%lld\n",bestf,cs,cp,it);}
        else setup(bestA);
    }
    fprintf(stderr,"final %d iters %lld\n",bestf,it);
}
