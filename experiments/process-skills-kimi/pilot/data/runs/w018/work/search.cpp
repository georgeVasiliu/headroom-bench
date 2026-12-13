#include <bits/stdc++.h>
using namespace std;
const int N=20;
int a[N][N],pos[N][N],bestA[N][N];
int totalScore=0,bestScore=-1; mt19937 rng(1234567);
int pairScore(int r,int s){
 int z=0;
 for(int c=0;c<N;c++){
  int d=pos[r][a[s][c]];
  if(d>c && a[s][d]==a[r][c]) z++;
 }
 return z;
}
int allScore(){int z=0;for(int r=0;r<N;r++)for(int s=r+1;s<N;s++)z+=pairScore(r,s);return z;}
void makePos(){for(int r=0;r<N;r++)for(int c=0;c<N;c++)pos[r][a[r][c]]=c;}
int affected(int r,int s){int z=0;for(int i=0;i<N;i++)if(i!=r&&i!=s)z+=pairScore(r,i)+pairScore(s,i);z+=pairScore(r,s);return z;}
void save(const char* path){ofstream f(path);for(int r=0;r<N;r++){for(int c=0;c<N;c++)f<<bestA[r][c]<<(c+1==N?'\n':' ');}}
void checkBest(){if(totalScore>bestScore){bestScore=totalScore;memcpy(bestA,a,sizeof a);save("/work/candidate.txt");cerr<<"BEST "<<bestScore<<"\n";}}
struct Move{int r,s; vector<int> cs; int oldaff,newaff,delta;};
Move getMove(bool multi=false){
 Move m; m.r=rng()%N; do m.s=rng()%N;while(m.s==m.r);if(m.r>m.s)swap(m.r,m.s);
 int r=m.r,s=m.s; bool seen[N]={}; vector<vector<int>> cyc;
 for(int c=0;c<N;c++)if(!seen[c]){vector<int> v;int x=c;do{seen[x]=1;v.push_back(x);x=pos[r][a[s][x]];}while(x!=c);if(v.size()>1)cyc.push_back(v);}
 if(cyc.empty()){m.cs.clear();return m;}
 int k=rng()%cyc.size();m.cs=cyc[k];
 if(multi && cyc.size()>1 && rng()%3==0){for(int j=0;j<(int)cyc.size();j++)if(j!=k && rng()%2)m.cs.insert(m.cs.end(),cyc[j].begin(),cyc[j].end());}
 m.oldaff=affected(r,s);
 for(int c:m.cs){swap(a[r][c],a[s][c]);pos[r][a[r][c]]=c;pos[s][a[s][c]]=c;}
 m.newaff=affected(r,s);m.delta=m.newaff-m.oldaff;
 return m;
}
void undo(const Move&m){int r=m.r,s=m.s;for(int c:m.cs){swap(a[r][c],a[s][c]);pos[r][a[r][c]]=c;pos[s][a[s][c]]=c;}}
int main(int argc,char**argv){
 double secs=argc>1?atof(argv[1]):20; unsigned seed=argc>2?atoi(argv[2]):1234567;rng.seed(seed); double tmax=argc>3?atof(argv[3]):5.0; int epoch=argc>4?atoi(argv[4]):500000;
 ifstream f("/work/solution.txt");for(int r=0;r<N;r++)for(int c=0;c<N;c++)f>>a[r][c];makePos();totalScore=allScore();checkBest();
 auto start=chrono::steady_clock::now(); long long it=0,acc=0; double temp=tmax;
 while(chrono::duration<double>(chrono::steady_clock::now()-start).count()<secs){
  // repeated annealing epochs, restarting from global best
  if(it%epoch==0){if(it){cerr<<"EPOCH current "<<totalScore<<" best "<<bestScore<<"\n";memcpy(a,bestA,sizeof a);makePos();totalScore=allScore();} temp=tmax;}
  double frac=(it%epoch)/(double)epoch; temp=tmax*pow(0.05/tmax,frac);
  Move m=getMove(true);if(m.cs.empty()){it++;continue;}
  bool accept=m.delta>=0 || uniform_real_distribution<double>(0,1)(rng)<exp(m.delta/temp);
  if(accept){totalScore+=m.delta;acc++;checkBest();}else undo(m);
  it++;
 }
 cerr<<"END it "<<it<<" acc "<<acc<<" current "<<totalScore<<" best "<<bestScore<<" recomputed "<<allScore()<<"\n";
}
