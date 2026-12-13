#include <bits/stdc++.h>
using namespace std;
long long energy(const vector<int>&x){long long E=0; for(int d=1;d<=650;d++){int s=0;for(int i=d;i<=650;i+=d){s+=x[i];E+=s*s;}}return E;}
int main(){vector<int>x(651);for(int i=1;i<=650;i++)x[i]=(i%2?1:-1);cout<<energy(x)<<"\n";mt19937 g(1);for(int i=1;i<=650;i++)x[i]=g()%2?1:-1;cout<<energy(x)<<"\n";}
