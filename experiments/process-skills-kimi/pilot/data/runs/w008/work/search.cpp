#include <bits/stdc++.h>
using namespace std;
struct Group { int b, start, dir, len, mask; };
static const int DY=8,DZ=9,NB=72;
int neighB[NB][4];
uint64_t rngstate=0x9e3779b97f4a7c15ULL;
inline uint64_t rng64(){uint64_t x=rngstate;x^=x>>12;x^=x<<25;x^=x>>27;rngstate=x;return x*2685821657736338717ULL;}
inline int rnd(int n){return (int)(rng64()%n);}
inline double urand(){return (rng64()>>11)*(1.0/9007199254740992.0);}
vector<Group> bestg;
int bestscore=0;
void saveg(const vector<Group>& g, const string& path="/work/solution.txt"){
    ofstream f(path);
    for(auto &a:g) for(int k=0;k<a.len;k++){
        int x=(a.start+a.dir*k)%7; if(x<0)x+=7;
        int y=a.b/DZ,z=a.b%DZ;
        f<<x<<" "<<y<<" "<<z<<"\n";
    }
}
int glen(const vector<Group>&g){int s=0;for(auto&a:g)s+=a.len;return s;}
void consider(const vector<Group>&g){
    int s=glen(g);
    if(s>bestscore){
        bestscore=s;bestg=g;saveg(g);
        cerr<<"BEST "<<bestscore<<" groups "<<g.size()<<"\n";
    }
}
struct Move{int b,start,dir,len,mask,score;};
int main(int argc,char**argv){
    double timelimit=argc>1?atof(argv[1]):20.0;
    if(argc>2)rngstate=strtoull(argv[2],0,10);
    for(int y=0;y<DY;y++)for(int z=0;z<DZ;z++){
        int b=y*DZ+z;
        neighB[b][0]=((y+1)%DY)*DZ+z; neighB[b][1]=((y+DY-1)%DY)*DZ+z;
        neighB[b][2]=y*DZ+(z+1)%DZ; neighB[b][3]=y*DZ+(z+DZ-1)%DZ;
    }
    // Read the current solution as grouped x-arcs, if possible.
    ifstream f("/work/solution.txt"); vector<array<int,3>> p; array<int,3> a;
    while(f>>a[0]>>a[1]>>a[2])p.push_back(a);
    vector<Group> cur; bool ok=!p.empty();
    for(int i=0;i<(int)p.size()&&ok;){
        int b=p[i][1]*DZ+p[i][2], j=i+1;
        while(j<(int)p.size()&&p[j][1]*DZ+p[j][2]==b)j++;
        int L=j-i;if(L>6){ok=false;break;}
        int d=0;if(L==1)d=1;else {int dx=p[i+1][0]-p[i][0];if(dx==1||dx==-6)d=1;else if(dx==-1||dx==6)d=-1;else ok=false;}
        int mask=0;for(int k=i;k<j;k++)mask|=1<<p[k][0];
        cur.push_back({b,p[i][0],d,L,mask});i=j;
    }
    if(ok){bestg=cur;bestscore=glen(cur);cerr<<"Loaded "<<bestscore<<" in "<<cur.size()<<" groups\n";}
    auto starttime=chrono::steady_clock::now();
    long long iter=0;
    vector<Group> g; bool used[NB];
    while(true){
        if((iter&255)==0){double t=chrono::duration<double>(chrono::steady_clock::now()-starttime).count();if(t>timelimit)break;}
        iter++;
        g.clear();memset(used,0,sizeof(used));
        int mode=rnd(100);
        if(!bestg.empty() && mode<65){
            // Regrow a suffix of the incumbent, sometimes after reversal.
            g=bestg;
            if(rnd(2)){
                reverse(g.begin(),g.end());
                for(auto &q:g){q.start=(q.start+q.dir*(q.len-1))%7;if(q.start<0)q.start+=7;q.dir=-q.dir;}
            }
            int keep;
            if(mode<15) keep=rnd((int)g.size()+1);
            else {
                // Usually retain a substantial prefix but remove enough to escape.
                keep=(int)g.size()-1-rnd(min((int)g.size(),12));
                if(keep<0)keep=0;
            }
            g.resize(keep);
            for(auto&q:g)used[q.b]=1;
        }
        if(g.empty()){
            int b=rnd(NB),st=rnd(7),d=rnd(2)?1:-1,L=1+rnd(6),mask=0;
            for(int k=0;k<L;k++){int x=(st+d*k)%7;if(x<0)x+=7;mask|=1<<x;}
            g.push_back({b,st,d,L,mask});used[b]=1;
        }
        double alpha=0.35+urand()*1.8;
        double degreew=urand()*1.5;
        while(true){
            Group &a=g.back();
            int exit=(a.start+a.dir*(a.len-1))%7;if(exit<0)exit+=7;
            vector<Move> moves;
            for(int ni=0;ni<4;ni++){
                int b=neighB[a.b][ni];if(used[b])continue;
                int conflict=0;
                for(auto &old:g)if(old.b!=a.b){
                    // only four neighbors can conflict
                    for(int q=0;q<4;q++)if(neighB[b][q]==old.b){conflict|=old.mask;break;}
                }
                for(int di=0;di<2;di++){
                    int d=di?1:-1,mask=0;
                    for(int L=1;L<=6;L++){
                        int x=(exit+d*(L-1))%7;if(x<0)x+=7;mask|=1<<x;
                        if(L>1 && d==((di)?1:-1)){} // keep compiler simple
                        if((mask&a.mask)!=(1<<exit))continue;
                        if(mask&conflict)continue;
                        int deg=0;for(int q=0;q<4;q++)if(!used[neighB[b][q]])deg++;
                        // Avoid moves into a completely sealed cell unless it is long.
                        int sc=(int)(alpha*L*16)+degreew*deg*8+rnd(32);
                        if(deg==0 && L<4)sc-=40;
                        moves.push_back({b,exit,d,L,mask,sc});
                    }
                }
            }
            if(moves.empty())break;
            // Randomized restricted candidate list: one of the best few.
            nth_element(moves.begin(),moves.begin()+min((int)moves.size()-1,3),moves.end(),[](const Move&a,const Move&b){return a.score>b.score;});
            int top=min((int)moves.size(),1+rnd(min(4,(int)moves.size())));
            // nth_element only guarantees the fourth element; explicitly find among top scores.
            sort(moves.begin(),moves.end(),[](const Move&a,const Move&b){return a.score>b.score;});
            Move m=moves[rnd(top)];
            g.push_back({m.b,m.start,m.dir,m.len,m.mask});used[m.b]=1;
            consider(g);
            if(g.size()==NB)break;
        }
        consider(g);
    }
    cerr<<"Done iterations "<<iter<<" best "<<bestscore<<"\n";
    saveg(bestg);
}
