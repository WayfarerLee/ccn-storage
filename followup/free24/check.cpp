// Cross-check the free 2..4-group objectives on the unmodified incompatibility graph.
// Reimplements part of the branching logic of proofs/partition.cpp, but with
// several disjoint weighted cliques and independently rebuilt inputs.
// See README_KO.md for the argument for each pruning rule.
#include <sstream>
#include <iostream>
#include <algorithm>
#include <cstdint>
using namespace std;
constexpr int N=176;
int edge[N][N],n,goal,lump[N],clique_count,slots[N],remain[N],order[N];
int P,D,R; long long frontier, visited;
template<int K> struct Bounds{
    int unary[N][K]={};
    bool feasible(int left,int used,int paid){
        if(n-left==D && int(frontier++%P)!=R)return false;
        ++visited;
        if(!left)return paid<goal;
        // Determine a load for each group on each residual clique.
        int loads[50][K]={};
        int extra=paid;
        int forced=-1,key=-1;
        int preferred[N], second[N];
        for(int z=0;z<left;++z){
            int i=order[z],a=0,b=100000000;
            int c=lump[i],*cost=unary[i];
            for(int j=1;j<K;++j) {
                if(cost[j]<cost[a]){b=cost[a];a=j;}
                else b=min(b,cost[j]);
            }
            int gap=b-cost[a];
            if(gap>=remain[i] && remain[i]>key){key=remain[i];forced=z;}
            preferred[i]=a; second[i]=gap;
            if((extra+=cost[a])>=goal)return false;
            if(c>=0){
                int v=0;
                for(int j=1;j<K;++j)if(cost[j]+loads[c][j]*slots[c]<cost[v]+loads[c][v]*slots[c])v=j;
                ++loads[c][v];
            }
        }
        int choose=-1,best=-10000000;
        int allow[N],off[K][N],count[K]={};
        for(int z=0;z<left;++z){
            int i=order[z],value=remain[i]+min(second[i]*2,remain[i]*2);
            if(lump[i]==0)value-=1000000;
            if(value>best){choose=z;best=value;}
        }
        int slack=goal-extra;
        if(forced<0){
            for(int c=0;c<clique_count;++c)for(int j=0;j<K;++j)
                slack+=slots[c]*loads[c][j]*(loads[c][j]+1)/2;
            for(int z=0;z<left;++z){
                int i=order[z],c=lump[i],a=preferred[i],b=second[i];
                if(c>=0){
                    int v=0,u=100000000;
                    int low=unary[i][0]+slots[c]*loads[c][0];
                    for(int j=1;j<K;++j) {
                        int f=unary[i][j]+slots[c]*loads[c][j];
                        if(f<low){u=low;low=f;v=j;}
                        else u=min(u,f);
                    }
                    slack-=low-unary[i][a];a=v;b=u-low;preferred[i]=a;
                    if(slack<=0)return false;
                }
                allow[i]=b;
                for(int q=0;q<count[a] && allow[i];) {
                    int p=off[a][q];
                    int available=edge[i][p];
                    if(c>=0&&c==lump[p])available-=slots[c];
                    int debt=min(available,min(allow[p],allow[i]));
                    slack-=debt;
                    if(slack<=0)return false;
                    allow[p]-=debt;allow[i]-=debt;
                    if(allow[p]==0)off[a][q]=off[a][--count[a]];
                    else ++q;
                }
                if(allow[i])off[a][count[a]++]=i;
            }
            for(int z=0;z<left;++z){
                int i=order[z];
                if(allow[i]>=slack&&remain[i]>key){key=remain[i];forced=z;}
            }
        }
        if(forced>=0)choose=forced;
        swap(order[choose],order[left-1]);
        int i=order[left-1];
        for(int z=0;z<left-1;++z)remain[order[z]]-=edge[i][order[z]];
        int from=forced>=0?preferred[i]:0;
        int to=forced>=0?from+1:min(K,used+1);
        for(int j=from;j<to;++j){
            for(int z=0;z<left-1;++z)unary[order[z]][j]+=edge[i][order[z]];
            if(feasible(left-1,max(used,j+1),paid+unary[i][j]))return true;
            for(int z=0;z<left-1;++z)unary[order[z]][j]-=edge[i][order[z]];
        }
        for(int z=0;z<left-1;++z)remain[order[z]]+=edge[i][order[z]];
        swap(order[choose],order[left-1]);
        return false;
    }
};
int main(int argc,char**argv){
    if(argc!=4)return 2;
    istringstream parts(string(argv[1])+" "+argv[2]+" "+argv[3]);
    if(!(parts>>R>>P>>D)||R<0||P<=R||D<0||D>12)return 2;
    int K;
    if(!(cin>>n>>K>>goal>>clique_count)||n<1||n>N||D>n||K<2||K>4||goal<0||goal>300000||clique_count<0||clique_count>50)return 2;
    for(int c=0;c<clique_count;++c)if(!(cin>>slots[c])||slots[c]<1||slots[c]>16)return 2;
    for(int i=0;i<n;++i)if(!(cin>>lump[i])||lump[i]<-1||lump[i]>=clique_count)return 2;
    for(int i=0;i<n;++i){
        order[i]=i;
        for(int j=0;j<n;++j){
            if(!(cin>>edge[i][j])||edge[i][j]<0||edge[i][j]>300000)return 2;
            if(i==j&&edge[i][i])return 2;
            if(i>j&&edge[i][j]!=edge[j][i])return 2;
            if(i!=j&&lump[i]>=0&&lump[j]==lump[i]&&edge[i][j]<slots[lump[i]])return 2;
            remain[i]+=edge[i][j];
        }
    }
    long long twice=0;
    for(int i=0;i<n;++i)twice+=remain[i];
    if(twice>600000)return 2;
    bool found=K==2?Bounds<2>().feasible(n,0,0):K==3?Bounds<3>().feasible(n,0,0):Bounds<4>().feasible(n,0,0);
    cout<<R<<" "<<P<<" "<<D<<" "<<frontier<<" "<<visited<<endl;
    return found?3:0;
}
