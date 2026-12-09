#include <bits/stdc++.h>
using namespace std;
typedef long long ll;
static int POOL=2000;
static const int SMAX=8005;
static int PMAX=4000005;
vector<int> sumc, prodc;
int cs=0,cp=0;
int nA=0; int A[128];
vector<int> sdelta, pdelta; vector<int> stouch, ptouch;
inline void bumpS(int k,int d){ if(sdelta[k]==0) stouch.push_back(k); sdelta[k]+=d; }
inline void bumpP(int k,int d){ if(pdelta[k]==0) ptouch.push_back(k); pdelta[k]+=d; }
inline void clearTmp(){ for(int k: stouch) sdelta[k]=0; stouch.clear(); for(int k: ptouch) pdelta[k]=0; ptouch.clear(); }
inline void moveTest(int idx,int v,int &dS,int &dP){
    int a=A[idx];
    for(int i=0;i<nA;i++){ int y=A[i]; bumpS(a+y,-1); bumpP(a*y,-1); }
    for(int i=0;i<nA;i++){ if(i==idx) continue; int y=A[i]; bumpS(v+y,1); bumpP(v*y,1); }
    bumpS(v+v,1); bumpP(v*v,1);
    dS=0;dP=0;
    for(int k: stouch){int o=sumc[k],nw=o+sdelta[k]; if(o>0&&nw==0)dS--; else if(o==0&&nw>0)dS++;}
    for(int k: ptouch){int o=prodc[k],nw=o+pdelta[k]; if(o>0&&nw==0)dP--; else if(o==0&&nw>0)dP++;}
    clearTmp();
}
inline void applyTmp(){
    for(int k: stouch){int o=sumc[k],nw=o+sdelta[k]; if(o>0&&nw==0)cs--; else if(o==0&&nw>0)cs++; sumc[k]=nw;}
    for(int k: ptouch){int o=prodc[k],nw=o+pdelta[k]; if(o>0&&nw==0)cp--; else if(o==0&&nw>0)cp++; prodc[k]=nw;}
    clearTmp();
}
inline void doMove(int idx,int v){
    int a=A[idx];
    for(int i=0;i<nA;i++){ int y=A[i]; bumpS(a+y,-1); bumpP(a*y,-1); }
    for(int i=0;i<nA;i++){ if(i==idx) continue; int y=A[i]; bumpS(v+y,1); bumpP(v*y,1); }
    bumpS(v+v,1); bumpP(v*v,1);
    applyTmp(); A[idx]=v;
}
void setup(vector<int>&S){
    sumc.assign(SMAX,0); prodc.assign(PMAX,0); sdelta.assign(SMAX,0); pdelta.assign(PMAX,0);
    nA=0; cs=cp=0;
    for(int v:S){ for(int i=0;i<nA;i++){int y=A[i]; bumpS(v+y,1); bumpP(v*y,1);} bumpS(v+v,1); bumpP(v*v,1); applyTmp(); A[nA++]=v; }
}
void writeOut(const char*f,vector<int>a){sort(a.begin(),a.end()); ofstream g(f); for(int x:a) g<<x<<"\n";}
int main(int argc,char**argv){
    double TL=atof(argv[1]); const char*outf=argv[2]; const char*startf=argc>3?argv[3]:"";
    mt19937 rng(atoi(argc>4?argv[4]:"1"));
    clock_t t0=clock();
    vector<int> S;
    if(startf[0]){ ifstream f(startf); int x; while(f>>x) S.push_back(x);} else { for(int i=1;i<=100;i++)S.push_back(i);}
    setup(S);
    int bestf=cs+cp; vector<int> bestA(A,A+nA);
    fprintf(stderr,"start f=%d s=%d p=%d\n",bestf,cs,cp);
    int curf=bestf;
    while((double)(clock()-t0)/CLOCKS_PER_SEC<TL){
        // best-improvement sweep over random subset of candidates
        int bd=0,bi=-1,bv=-1;
        int ncand=min(POOL,300);
        for(int t=0;t<ncand;t++){
            int v=1+rng()%POOL; bool inA=false; for(int i=0;i<nA;i++) if(A[i]==v){inA=true;break;} if(inA) continue;
            for(int idx=0;idx<nA;idx++){
                int dS,dP; moveTest(idx,v,dS,dP);
                if(dS+dP<bd){bd=dS+dP;bi=idx;bv=v;}
            }
        }
        if(bi>=0){ doMove(bi,bv); curf+=bd;
            if(curf<bestf){bestf=curf;bestA.assign(A,A+nA); writeOut(outf,bestA); fprintf(stderr,"best %d s=%d p=%d\n",bestf,cs,cp);} 
            continue;
        }
        // no improvement: perturb
        int k=1+rng()%4;
        for(int i=0;i<k;i++){int idx=rng()%nA; int v=1+rng()%POOL; bool inA=false; for(int j=0;j<nA;j++) if(A[j]==v){inA=true;break;} if(inA)continue; int dS,dP; moveTest(idx,v,dS,dP); doMove(idx,v); curf+=dS+dP;}
        if(curf>bestf+30){ setup(bestA); curf=bestf; }
    }
    fprintf(stderr,"final %d\n",bestf);
}
