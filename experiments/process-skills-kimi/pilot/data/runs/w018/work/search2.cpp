#include <bits/stdc++.h>
using namespace std; const int N=20;
int a[2][N][N],p[2][N][N],bestA[N][N],totalScore,bestScore; mt19937 rng(1);
int pairScore(int o,int r,int s){int z=0;for(int c=0;c<N;c++){int d=p[o][r][a[o][s][c]];if(d>c&&a[o][s][d]==a[o][r][c])z++;}return z;}
int allScore(int o=0){int z=0;for(int r=0;r<N;r++)for(int s=r+1;s<N;s++)z+=pairScore(o,r,s);return z;}
void makePos(){for(int o=0;o<2;o++)for(int r=0;r<N;r++)for(int c=0;c<N;c++)p[o][r][a[o][r][c]]=c;}
int affected(int o,int r,int s){int z=pairScore(o,r,s);for(int i=0;i<N;i++)if(i!=r&&i!=s)z+=pairScore(o,r,i)+pairScore(o,s,i);return z;}
void save(){ofstream f("/work/candidate.txt");for(int r=0;r<N;r++)for(int c=0;c<N;c++)f<<bestA[r][c]<<(c==N-1?'\n':' ');}
void checkBest(){if(totalScore>bestScore){bestScore=totalScore;memcpy(bestA,a[0],sizeof bestA);save();cerr<<"BEST "<<bestScore<<"\n";}}
struct Move{int o,r,s,oldaff,delta;vector<int>cs;};
void flipCell(int o,int r,int s,int c){
 int x=a[o][r][c],y=a[o][s][c]; a[o][r][c]=y;a[o][s][c]=x;
 p[o][r][y]=c;p[o][s][x]=c;
 a[1-o][c][r]=y;a[1-o][c][s]=x;
 p[1-o][c][y]=r;p[1-o][c][x]=s;
}
Move getMove(){Move m;m.o=rng()%2;m.r=rng()%N;do m.s=rng()%N;while(m.s==m.r);if(m.r>m.s)swap(m.r,m.s);int o=m.o,r=m.r,s=m.s;
 bool seen[N]={};vector<vector<int>>cy;for(int c=0;c<N;c++)if(!seen[c]){vector<int>v;int x=c;do{seen[x]=1;v.push_back(x);x=p[o][r][a[o][s][x]];}while(x!=c);if(v.size()>1)cy.push_back(v);}
 if(cy.empty())return m;int k=rng()%cy.size();m.cs=cy[k];if(cy.size()>1&&rng()%3==0)for(int j=0;j<(int)cy.size();j++)if(j!=k&&rng()%2)m.cs.insert(m.cs.end(),cy[j].begin(),cy[j].end());
 m.oldaff=affected(o,r,s);for(int c:m.cs)flipCell(o,r,s,c);m.delta=affected(o,r,s)-m.oldaff;return m;
}
void undo(const Move&m){for(int c:m.cs)flipCell(m.o,m.r,m.s,c);}
void restart(){for(int r=0;r<N;r++)for(int c=0;c<N;c++){a[0][r][c]=bestA[r][c];a[1][c][r]=bestA[r][c];}makePos();totalScore=allScore();}
int main(int argc,char**argv){double secs=argc>1?atof(argv[1]):20;unsigned seed=argc>2?atoi(argv[2]):1;double tmax=argc>3?atof(argv[3]):1.5;int epoch=argc>4?atoi(argv[4]):1000000;rng.seed(seed);
 ifstream f("/work/solution.txt");for(int r=0;r<N;r++)for(int c=0;c<N;c++){f>>a[0][r][c];a[1][c][r]=a[0][r][c];}makePos();totalScore=allScore();bestScore=-1;checkBest();
 auto st=chrono::steady_clock::now();long long it=0,acc=0;while(chrono::duration<double>(chrono::steady_clock::now()-st).count()<secs){
 if(it%epoch==0){if(it){cerr<<"EPOCH cur "<<totalScore<<" best "<<bestScore<<"\n";restart();}}
 double frac=(it%epoch)/(double)epoch,T=tmax*pow(0.05/tmax,frac);Move m=getMove();if(m.cs.empty()){it++;continue;}
 if(m.delta>=0||uniform_real_distribution<double>(0,1)(rng)<exp(m.delta/T)){totalScore+=m.delta;acc++;checkBest();}else undo(m);it++;
 }
 cerr<<"END "<<it<<" acc "<<acc<<" cur "<<totalScore<<" best "<<bestScore<<" check "<<allScore()<<"\n";
}
