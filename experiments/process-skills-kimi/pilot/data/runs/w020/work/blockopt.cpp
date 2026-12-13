#include <bits/stdc++.h>
using namespace std;const int N=20,M=10;using Sq=array<array<unsigned char,N>,N>;
uint64_t rs=88172645463325252ULL;inline uint32_t rnd(){rs^=rs<<7;rs^=rs>>9;return rs;}
int score(const Sq&L){int z=0,pos[N],p[N];for(int r=0;r<N;r++)for(int s=r+1;s<N;s++){for(int c=0;c<N;c++)pos[L[s][c]]=c;for(int c=0;c<N;c++)p[c]=pos[L[r][c]];for(int c=0;c<N;c++)if(p[c]>c&&p[p[c]]==c)z++;}return z;}
void save(const Sq&L,string p){ofstream f(p);for(int r=0;r<N;r++){for(int c=0;c<N;c++)f<<(int)L[r][c]<<(c==N-1?'\n':' ');}}
Sq load(string p){Sq L;ifstream f(p);int x;for(int r=0;r<N;r++)for(int c=0;c<N;c++){f>>x;L[r][c]=x;}return L;}
struct Move{int a,b,t,x,y;};
void doMove(Sq&L,const Move&m){
 int ro=m.a*M,co=m.b*M;
 if(m.t==0){for(int j=0;j<M;j++)swap(L[ro+m.x][co+j],L[ro+m.y][co+j]);}
 else if(m.t==1){for(int i=0;i<M;i++)swap(L[ro+i][co+m.x],L[ro+i][co+m.y]);}
 else {for(int i=0;i<M;i++)for(int j=0;j<M;j++){if(L[ro+i][co+j]==m.x)L[ro+i][co+j]=m.y;else if(L[ro+i][co+j]==m.y)L[ro+i][co+j]=m.x;}}
}
int main(int argc,char**argv){
 Sq L=load(argv[1]);long long its=argc>2?atoll(argv[2]):10000000;rs^=argc>3?strtoull(argv[3],0,10):1;int cur=score(L),best=cur;Sq bestL=L;cerr<<"start "<<cur<<"\n";long long acc=0;
 for(long long it=1;it<=its;it++){
  int phase=(it-1)%500000;if(phase==0&&it>1){L=bestL;cur=best;}
  double T=3.0*pow(0.01/3.0,phase/500000.0);
  Move m{(int)(rnd()&1),(int)(rnd()&1),(int)(rnd()%3),(int)(rnd()%M),(int)(rnd()%M)};if(m.x==m.y)continue;
  if(m.t==2){m.x+=m.b*M;m.y+=m.b*M;} // symbols used in this column macro; actually block symbol group depends on a xor b
  if(m.t==2){m.x-=m.b*M;m.y-=m.b*M;int sg=(m.a^m.b)*M;m.x+=sg;m.y+=sg;}
  doMove(L,m);int ns=score(L),de=ns-cur;
  if(de>=0||(double)rnd()/4294967296.0<exp(de/T)){cur=ns;acc++;}else doMove(L,m);
  if(cur>best){best=cur;bestL=L;save(L,"/work/block_best.txt");if(best>1100)cerr<<"BEST "<<best<<" it "<<it<<"\n";}
 }
 save(bestL,"/work/block_best.txt");cerr<<"done "<<best<<" acc "<<acc<<"\n";
}
