#include <bits/stdc++.h>
using namespace std;
typedef long long ll;
static const int POOL=2000;
static const int SMAX=4005;
static const int PMAX=POOL*POOL+5;
int sumc[SMAX], prodc[PMAX];
int cs=0,cp=0;
int nA=0; int A[128];
// temp delta structures
int sdelta[SMAX]; vector<int> stouch;
int pdelta[PMAX]; vector<int> ptouch; // large; ok
inline void applyDelta(){
    for(int k: stouch){ int o=sumc[k], nw=o+sdelta[k]; if(o>0&&nw==0)cs--; else if(o==0&&nw>0)cs++; sumc[k]=nw; sdelta[k]=0;}
    stouch.clear();
    for(int k: ptouch){ int o=prodc[k], nw=o+pdelta[k]; if(o>0&&nw==0)cp--; else if(o==0&&nw>0)cp++; prodc[k]=nw; pdelta[k]=0;}
    ptouch.clear();
}
inline void bumpS(int k,int d){ if(sdelta[k]==0) stouch.push_back(k); sdelta[k]+=d; }
inline void bumpP(int k,int d){ if(pdelta[k]==0) ptouch.push_back(k); pdelta[k]+=d; }
void addElem(int v){ // v not in A
    for(int i=0;i<nA;i++){ int y=A[i]; bumpS(v+y,-1); bumpP(v*y,-1);} // -1 means "will be added": use sign convention: we compute new = old + delta; adding -> +1
    // fix: use +1
}
// redo with correct signs
inline void moveTest(int idx,int v,int &dS,int &dP){
    int a=A[idx];
    // removals
    for(int i=0;i<nA;i++){ int y=A[i]; bumpS(a+y,-1); bumpP((ll)a*y>PMAX-1?PMAX-1:(int)((ll)a*y),-1); }
    // additions: v with all y != a, plus v with v
    for(int i=0;i<nA;i++){ if(i==idx) continue; int y=A[i]; bumpS(v+y,1); bumpP((ll)v*y>PMAX-1?PMAX-1:(int)((ll)v*y),1); }
    bumpS(v+v,1); bumpP((ll)v*v>PMAX-1?PMAX-1:(int)((ll)v*v),1);
    // compute deltas without applying
    dS=0;dP=0;
    for(int k: stouch){int o=sumc[k],nw=o+sdelta[k]; if(o>0&&nw==0)dS--; else if(o==0&&nw>0)dS++;}
    for(int k: ptouch){int o=prodc[k],nw=o+pdelta[k]; if(o>0&&nw==0)dP--; else if(o==0&&nw>0)dP++;}
    // clear without applying
    for(int k: stouch) sdelta[k]=0; stouch.clear();
    for(int k: ptouch) pdelta[k]=0; ptouch.clear();
}
inline void doMove(int idx,int v){
    int a=A[idx];
    for(int i=0;i<nA;i++){ int y=A[i]; bumpS(a+y,-1); bumpP(a*y,-1); }
    for(int i=0;i<nA;i++){ if(i==idx) continue; int y=A[i]; bumpS(v+y,1); bumpP(v*y,1); }
    bumpS(v+v,1); bumpP(v*v,1);
    applyDelta();
    A[idx]=v;
}
void doAdd(int v){
    for(int i=0;i<nA;i++){int y=A[i]; bumpS(v+y,1); bumpP(v*y,1);}
    bumpS(v+v,1); bumpP(v*v,1); applyDelta(); A[nA++]=v;
}
void doRemove(int idx){
    int a=A[idx];
    for(int i=0;i<nA;i++){int y=A[i]; bumpS(a+y,-1); bumpP(a*y,-1);}
    A[idx]=A[--nA];
}
int main(int argc,char**argv){
    // mode: greedy then ILS ; args: time, outfile
    double TL=atof(argv[1]); const char*outf=argv[2];
    memset(sumc,0,sizeof(sumc)); memset(prodc,0,sizeof(prodc));
    memset(sdelta,0,sizeof(sdelta)); memset(pdelta,0,sizeof(pdelta));
    mt19937 rng(987654321);
    clock_t t0=clock();
    int bestf=1<<30; vector<int> bestA;
    // greedy: add 100 elements minimizing f
    nA=0;cs=0;cp=0;
    vector<int> used(POOL+1,0);
    for(int step=0;step<100;step++){
        int bv=-1,bd=1<<30;
        int start=1+rng()%POOL;
        for(int t=0;t<POOL;t++){
            int v=(start+t-1)%POOL+1; if(used[v])continue;
            // test add
            for(int i=0;i<nA;i++){int y=A[i]; bumpS(v+y,1); bumpP(v*y,1);} bumpS(v+v,1); bumpP(v*v,1);
            int dS=0,dP=0;
            for(int k: stouch){int o=sumc[k],nw=o+sdelta[k]; if(o>0&&nw==0)dS--; else if(o==0&&nw>0)dS++;}
            for(int k: ptouch){int o=prodc[k],nw=o+pdelta[k]; if(o>0&&nw==0)dP--; else if(o==0&&nw>0)dP++;}
            for(int k: stouch) sdelta[k]=0; stouch.clear();
            for(int k: ptouch) pdelta[k]=0; ptouch.clear();
            int f=cs+cp+dS+dP;
            if(f<bd){bd=f;bv=v;}
        }
        doAdd(bv); used[bv]=1;
    }
    bestf=cs+cp; bestA.assign(A,A+nA);
    fprintf(stderr,"greedy f=%d s=%d p=%d\n",bestf,cs,cp);
    // ILS
    int curf=cs+cp;
    while((double)(clock()-t0)/CLOCKS_PER_SEC<TL){
        // local search pass: random order over candidates and indices, first improvement
        bool improved=true;
        while(improved && (double)(clock()-t0)/CLOCKS_PER_SEC<TL){
            improved=false;
            int start=1+rng()%POOL;
            for(int t=0;t<POOL;t++){
                int v=(start+t-1)%POOL+1;
                bool inA=false; for(int i=0;i<nA;i++) if(A[i]==v){inA=true;break;}
                if(inA) continue;
                int start2=rng()%nA;
                for(int u=0;u<nA;u++){
                    int idx=(start2+u)%nA;
                    int dS,dP; moveTest(idx,v,dS,dP);
                    if(dS+dP<0){ doMove(idx,v); improved=true; curf+=dS+dP; break;}
                }
            }
        }
        if(curf<bestf){bestf=curf; bestA.assign(A,A+nA);
            vector<int> s(bestA.begin(),bestA.end()); sort(s.begin(),s.end());
            ofstream g(outf); for(int x:s) g<<x<<"\n"; g.close();
            fprintf(stderr,"best %d\n",bestf);
        }
        // perturb
        int k=1+rng()%3;
        for(int i=0;i<k;i++){ int idx=rng()%nA; int v=1+rng()%POOL; bool inA=false; for(int j=0;j<nA;j++) if(A[j]==v){inA=true;break;} if(inA)continue;
            int dS,dP; moveTest(idx,v,dS,dP); doMove(idx,v); curf+=dS+dP; }
    }
    fprintf(stderr,"final best %d\n",bestf);
    // also write final cur if better
}
