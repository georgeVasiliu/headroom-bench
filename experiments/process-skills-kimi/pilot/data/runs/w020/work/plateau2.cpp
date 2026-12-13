#include <bits/stdc++.h>
using namespace std;const int N=20;using Sq=array<array<unsigned char,N>,N>;
uint64_t rs=88172645463325252ULL;inline uint32_t rnd(){rs^=rs<<7;rs^=rs>>9;return rs;}
int pairscore(const Sq&L,int r,int s){if(r>s)swap(r,s);int pos[N],p[N],z=0;for(int c=0;c<N;c++)pos[L[s][c]]=c;for(int c=0;c<N;c++)p[c]=pos[L[r][c]];for(int c=0;c<N;c++)if(p[c]>c&&p[p[c]]==c)z++;return z;}
int score(const Sq&L){int z=0;for(int r=0;r<N;r++)for(int s=r+1;s<N;s++)z+=pairscore(L,r,s);return z;}
void flip(Sq&L,int r,int s,int c,int d){swap(L[r][c],L[r][d]);swap(L[s][c],L[s][d]);}
void save(const Sq&L,string p){ofstream f(p);for(int r=0;r<N;r++){for(int c=0;c<N;c++)f<<(int)L[r][c]<<(c==N-1?'\n':' ');}}
Sq load(string p){Sq L;ifstream f(p);int x;for(int r=0;r<N;r++)for(int c=0;c<N;c++){f>>x;L[r][c]=x;}return L;}
struct Move{int r,s,c,d,de;};
int main(int argc,char**argv){
 Sq L=load(argc>1?argv[1]:"/work/solution.txt"),bestL=L;int cur=score(L),best=cur;rs^=argc>3?strtoull(argv[3],0,10):1;int steps=argc>2?atoi(argv[2]):10000;
 int lastimp=0,restarts=0;auto st=chrono::steady_clock::now();
 for(int it=1;it<=steps;it++){
  int bde=-999,ties=0;Move bm{};int nm=0;
  for(int r=0;r<N;r++)for(int s=r+1;s<N;s++)for(int c=0;c<N;c++)for(int d=c+1;d<N;d++)if(L[r][c]==L[s][d]&&L[r][d]==L[s][c]){
   nm++;flip(L,r,s,c,d);int ns=0;for(int k=0;k<N;k++)if(k!=r&&k!=s)ns+=pairscore(L,r,k)+pairscore(L,s,k);ns+=pairscore(L,r,s);flip(L,r,s,c,d);
   int old=0;for(int k=0;k<N;k++)if(k!=r&&k!=s)old+=pairscore(L,r,k)+pairscore(L,s,k);old+=pairscore(L,r,s);int de=ns-old;
   if(de>bde){bde=de;bm={r,s,c,d,de};ties=1;}else if(de==bde&&rnd()%++ties==0)bm={r,s,c,d,de};
  }
  // Permit small downhill kicks after a long neutral plateau, otherwise take best.
  if(bde<0 || (bde==0&&it-lastimp>300)){
   L=bestL;cur=best;restarts++;lastimp=it;
   // random annealed kick sequence, biased to smallest losses
   for(int k=0;k<40;k++){
    vector<Move> ms;int worst=-999;
    for(int r=0;r<N;r++)for(int s=r+1;s<N;s++)for(int c=0;c<N;c++)for(int d=c+1;d<N;d++)if(L[r][c]==L[s][d]&&L[r][d]==L[s][c]){
     flip(L,r,s,c,d);int ns=0,old=0;for(int q=0;q<N;q++)if(q!=r&&q!=s){ns+=pairscore(L,r,q)+pairscore(L,s,q);old+=pairscore(L,r,q)+pairscore(L,s,q);}ns+=pairscore(L,r,s);old+=pairscore(L,r,s);flip(L,r,s,c,d);int de=ns-old;
     if(de>=-12)ms.push_back({r,s,c,d,de});
    }
    if(ms.empty())break;auto m=ms[rnd()%ms.size()];flip(L,m.r,m.s,m.c,m.d);cur+=m.de;
   }
   cur=score(L);continue;
  }
  flip(L,bm.r,bm.s,bm.c,bm.d);cur=score(L);
  if(it%100==0)cerr<<"it "<<it<<" cur "<<cur<<" actual "<<score(L)<<" best "<<best<<" delta "<<bde<<" moves "<<nm<<" restarts "<<restarts<<"\n";
  if(cur>best){best=cur;bestL=L;lastimp=it;save(L,"/work/plateau_best.txt");cerr<<"BEST "<<best<<" it "<<it<<"\n";}
 }
 save(bestL,"/work/plateau_best.txt");cerr<<"done best "<<best<<" cur "<<cur<<" restarts "<<restarts<<" secs "<<chrono::duration<double>(chrono::steady_clock::now()-st).count()<<"\n";
}
