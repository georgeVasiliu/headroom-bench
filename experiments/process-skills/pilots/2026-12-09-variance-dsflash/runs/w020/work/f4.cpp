#include <bits/stdc++.h>
using namespace std;
static const int POOL=1600;
static vector<int> POOLV;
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
inline void moveTest(int idx,int v,int &dS,int &dP){
    int a=A[idx];
    for(int i=0;i<nA;i++){ int y=A[i]; bumpS(a+y,-1); bumpP(a*y,-1); }
    for(int i=0;i<nA;i++){ if(i==idx) continue; int y=A[i]; bumpS(v+y,1); bumpP(v*y,1); }
    bumpS(v+v,1); bumpP(v*v,1);
    dS=0;dP=0;
    for(int i=0;i<nst;i++){int k=stouch[i],o=sumc[k],nw=o+sdelta[k]; if(o>0&&nw==0)dS--; else if(o==0&&nw>0)dS++;}
    for(int i=0;i<npt;i++){int k=ptouch[i],o=prodc[k],nw=o+pdelta[k]; if(o>0&&nw==0)dP--; else if(o==0&&nw>0)dP++;}
    clearTmp();
}
inline void applyTmp(){
    for(int i=0;i<nst;i++){int k=stouch[i],o=sumc[k],nw=o+sdelta[k]; if(o>0&&nw==0)cs--; else if(o==0&&nw>0)cs++; sumc[k]=nw;}
    for(int i=0;i<npt;i++){int k=ptouch[i],o=prodc[k],nw=o+pdelta[k]; if(o>0&&nw==0)cp--; else if(o==0&&nw>0)cp++; prodc[k]=nw;}
    clearTmp();
}
inline void doMove(int idx,int v){
    int a=A[idx];
    for(int i=0;i<nA;i++){ int y=A[i]; bumpS(a+y,-1); bumpP(a*y,-1); }
    for(int i=0;i<nA;i++){ if(i==idx) continue; int y=A[i]; bumpS(v+y,1); bumpP(v*y,1); }
    bumpS(v+v,1); bumpP(v*v,1); applyTmp(); A[idx]=v;
}
void setup(const vector<int>&S){
    memset(sumc,0,sizeof(sumc)); memset(prodc,0,sizeof(prodc));
    memset(sdelta,0,sizeof(sdelta)); memset(pdelta,0,sizeof(pdelta)); nst=npt=0;
    nA=0; cs=cp=0;
    for(int v:S){ for(int i=0;i<nA;i++){int y=A[i]; bumpS(v+y,1); bumpP(v*y,1);} bumpS(v+v,1); bumpP(v*v,1); applyTmp(); A[nA++]=v; }
}
int main(int argc,char**argv){
    double TL=atof(argv[1]); const char*outf=argv[2]; const char*startf=argv[3]; unsigned seed=atoi(argv[4]);
    mt19937 rng(seed);
    vector<int> S; { ifstream f(startf); int x; while(f>>x) S.push_back(x); }
    { ifstream pf(argv[5]); int x; while(pf>>x) POOLV.push_back(x); fprintf(stderr,"pool %d\n",(int)POOLV.size()); }
    setup(S);
    int bestf=cs+cp; vector<int> bestA(A,A+nA);
    fprintf(stderr,"start %d s=%d p=%d\n",bestf,cs,cp);
    int curf=bestf;
    clock_t t0=clock();
    
    while((double)(clock()-t0)/CLOCKS_PER_SEC<TL){
        int bd=0,bi=-1,bv=-1;
        int ncand=60+rng()%60;
        for(int t=0;t<ncand;t++){
            int v=POOLV[rng()%POOLV.size()]; bool inA=false; for(int i=0;i<nA;i++) if(A[i]==v){inA=true;break;} if(inA)continue;
            for(int idx=0;idx<nA;idx++){
                int dS,dP; moveTest(idx,v,dS,dP);
                if(dS+dP<bd){bd=dS+dP;bi=idx;bv=v;}
            }
        }
        if(bi>=0){ doMove(bi,bv); curf+=bd;
            if(curf<bestf){bestf=curf;bestA.assign(A,A+nA); vector<int> s(bestA); sort(s.begin(),s.end());
                ofstream g(outf); for(int x:s) g<<x<<"\n"; g.close(); fprintf(stderr,"best %d s=%d p=%d\n",bestf,cs,cp);} 
            continue; }
        int k=1+rng()%4;
        for(int i=0;i<k;i++){int idx=rng()%nA; int v=POOLV[rng()%POOLV.size()]; bool inA=false; for(int j=0;j<nA;j++) if(A[j]==v){inA=true;break;} if(inA)continue; int dS,dP; moveTest(idx,v,dS,dP); doMove(idx,v); curf+=dS+dP;}
        if(curf>bestf+20){ setup(bestA); curf=bestf; }
    }
    fprintf(stderr,"final %d\n",bestf);
}
