#include <bits/stdc++.h>
using namespace std;
typedef long long ll;
static int N=100;
ll S[6000],P[6000];
int K;
inline int evalA(const vector<ll>&A){
    K=0;
    for(int i=0;i<N;i++)for(int j=i;j<N;j++){S[K]=A[i]+A[j];P[K]=A[i]*A[j];K++;}
    sort(S,S+K); sort(P,P+K);
    int cs=1,cp=1;
    for(int i=1;i<K;i++){if(S[i]!=S[i-1])cs++; if(P[i]!=P[i-1])cp++;}
    return cs+cp;
}
inline void stats(const vector<ll>&A,int&cs,int&cp){
    K=0;
    for(int i=0;i<N;i++)for(int j=i;j<N;j++){S[K]=A[i]+A[j];P[K]=A[i]*A[j];K++;}
    sort(S,S+K); sort(P,P+K);
    cs=1;cp=1;
    for(int i=1;i<K;i++){if(S[i]!=S[i-1])cs++; if(P[i]!=P[i-1])cp++;}
}
int main(int argc,char**argv){
    // read start from file argv[1], time limit argv[2]
    vector<ll> A; { ifstream f(argv[1]); ll x; while(f>>x) A.push_back(x); }
    if((int)A.size()!=N){fprintf(stderr,"bad size %d\n",(int)A.size());return 1;}
    sort(A.begin(),A.end());
    double TL=atof(argv[2]);
    int cs,cp; stats(A,cs,cp);
    int best=cs+cp;
    fprintf(stderr,"start %d (s=%d p=%d)\n",best,cs,cp);
    // candidate pool
    vector<ll> pool;
    for(int v=1;v<=2000;v++) pool.push_back(v);
    mt19937_64 rng(12345);
    clock_t t0=clock();
    vector<ll> cur=A; int curf=best;
    long long iters=0;
    while((double)(clock()-t0)/CLOCKS_PER_SEC<TL){
        iters++;
        // pick random candidate v not in cur
        ll v=pool[rng()%pool.size()];
        if(binary_search(cur.begin(),cur.end(),v)) continue;
        // try removing each element
        int bi=-1,bestf=curf;
        // evaluate in random order, first improvement
        int start=rng()%N;
        for(int t=0;t<N;t++){
            int idx=(start+t)%N;
            vector<ll> B=cur; B[idx]=v; sort(B.begin(),B.end());
            int f=evalA(B);
            if(f<bestf){bestf=f;bi=idx;break;}
        }
        if(bi>=0){
            cur[bi]=v; sort(cur.begin(),cur.end()); curf=bestf;
            if(curf<best){best=curf; stats(cur,cs,cp); printf("%d %d %d\n",best,cs,cp); fflush(stdout);
                ofstream g(argv[3]); for(ll x:cur) g<<x<<"\n"; }
        }
    }
    fprintf(stderr,"iters %lld best %d\n",iters,best);
}
