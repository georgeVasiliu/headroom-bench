#include <bits/stdc++.h>
using namespace std; int n=5,a[5][5],cnt=0,best=-1,besta[5][5]; long long nodes=0;
int score(){int z=0;for(int r=0;r<n;r++)for(int s=r+1;s<n;s++)for(int c=0;c<n;c++)for(int d=c+1;d<n;d++)if(a[r][c]==a[s][d]&&a[r][d]==a[s][c])z++;return z;}
void dfs(int p){nodes++;if(p==n*n){cnt++;int z=score();if(z>best){best=z;memcpy(besta,a,sizeof a);cerr<<"best "<<best<<" at "<<cnt<<"\n";}return;}int r=p/n,c=p%n;if(c==0 || r==0){dfs(p+1);return;}
 for(int x=0;x<n;x++){bool ok=1;for(int j=0;j<c;j++)if(a[r][j]==x)ok=0;for(int i=0;i<r;i++)if(a[i][c]==x)ok=0;if(ok){a[r][c]=x;dfs(p+1);}}
}
int main(){for(int i=0;i<n;i++){a[0][i]=i;a[i][0]=i;}dfs(n+1);cerr<<"cnt "<<cnt<<" best "<<best<<" nodes "<<nodes<<"\n";for(int i=0;i<n;i++){for(int j=0;j<n;j++)cout<<besta[i][j]<<' ';cout<<'\n';}}
