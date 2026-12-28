// Independently check the class inequality for all subsets with exactly h
// clique vertices. Each process covers one h. The Python front end supplies
// the original graph, positive prices only, and a new deterministic clique.
// See README_KO.md for the reduction, integer bounds and proof of pruning.
#include <algorithm>
#include <functional>
#include <sstream>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <vector>
using Val=std::int64_t;
constexpr int Cap=180;
int n,m,h,size_[Cap],absent[Cap];
Val scale,limit,price[Cap],edge[Cap][Cap],count_nodes;
struct Triple {Val fine; int j,k;};
std::vector<Triple> marks[Cap];
bool in[Cap];
Val credit[Cap],value[Cap],clique[Cap];
struct List {int a[Cap]; int len=0;};
// Maximal contribution from exactly h vertices of the singleton clique,
// including cross edges to the already selected outside vertices.
Val top() {
    Val temp[Cap];
    for(int j=0;j<m;++j)temp[j]=clique[j];
    if(h>0&&h<m)std::nth_element(temp,temp+h,temp+m,std::greater<Val>());
    Val s=-scale*h*(h-1)/2;
    for(int j=0;j<h;++j)s+=temp[j];
    return s;
}
// Cover losses with nonnegative edge amounts. A vertex lends at most
// its current credit. Each edge can cover at most its own weighted cost.
// Either its endpoints are both taken (pay edge cost), or a missing
// endpoint supplies the covered loss from its unused credit.
Val bound(const List& pool) {
    Val spare[Cap],total=0;
    for(int a=0;a<pool.len;++a){
        int v=pool.a[a];Val x=credit[v];
        total+=x;
        for(int b=0;b<a&&x>0;++b) {
            int u=pool.a[b]; if(!edge[u][v]||!spare[b]) continue;
            Val take=std::min(x,std::min(edge[u][v],spare[b]));
            spare[b]-=take; x-=take;total-=take;
        }
        spare[a]=x;
    }
    return total;
}
void visit(const List& pool,Val now) {
    ++count_nodes;
    Val candidate=now+top();
    if(candidate>limit){ std::cout<<"violated "<<candidate<<" at h="<<h<<"\n"; std::exit(3); }
    if(!pool.len || candidate+bound(pool)<=limit)return;
    int x=pool.a[0];
    Val q=value[x];
    // A triple is charged just as its second member is selected.
    for(auto t:marks[x]) if(in[t.j]!=in[t.k])q-=t.fine;
    in[x]=true;
    for(int j=0;j<m;++j)clique[j]-=edge[j][x];
    // up includes x, down excludes x. Nonpositive credits can be skipped
    // in the include subtree: removing that vertex cannot hurt any extension.
    List up,down;
    for(int a=1;a<pool.len;++a) {
        int j=pool.a[a];
        down.a[down.len++]=j;
        value[j]-=edge[x][j]; credit[j]-=edge[x][j];
        if(credit[j]>0)up.a[up.len++]=j;
    }
    visit(up,now+q);
    for(int a=1;a<pool.len;++a) {
        int j=pool.a[a];
        value[j]+=edge[x][j]; credit[j]+=edge[x][j];
    }
    for(int j=0;j<m;++j)clique[j]+=edge[j][x];
    in[x]=false;
    visit(down,now);
}
int main(int argc,char** argv){
    if(argc!=2)return 1;
    std::istringstream arg(argv[1]);
    if(!(arg>>h) || !arg.eof())return 2;
    int t;
    if(!(std::cin>>n>>m>>t>>scale>>limit))return 2;
    if(n>Cap||n<1||m<1||m>n||h<0||h>m||t<0||t>1000||scale<1||scale>1000000||limit<0||limit>100000000000LL)return 2;
    for(int j=0;j<n;++j) {
        if(!(std::cin>>size_[j]))return 2;
        if(size_[j]<1||size_[j]>767||(j<m&&size_[j]!=1))return 2;
    }
    for(int j=0;j<n;++j) {
        if(!(std::cin>>price[j]))return 2;
        if(price[j]<1||price[j]>10000000000LL)return 2;
    }
    for(int i=0;i<n;++i)for(int j=0;j<n;++j) {
        int b; if(!(std::cin>>b))return 2;
        if(!(b==0||b==1)||(i==j&&b)||(i!=j&&i<m&&j<m&&!b))return 2;
        edge[i][j]=scale*size_[i]*size_[j]*b;
        if(i>j&&edge[i][j]!=edge[j][i])return 2;
        if(j<m&&!b)++absent[i];
    }
    for(int a=0;a<t;++a) {
        int i,j,k;Val p;
        if(!(std::cin>>p>>i>>j>>k))return 2;
        if(p<1||p>10000000000LL||i==j||j==k||i==k||std::min({i,j,k})<m||std::max({i,j,k})>=n)return 2;
        marks[i].push_back({p,j,k}); marks[j].push_back({p,k,i}); marks[k].push_back({p,i,j});
    }
    std::cin>>std::ws;
    if(!std::cin.eof())return 2;
    List pool;
    for(int j=0;j<m;++j)clique[j]=price[j];
    for(int x=m;x<n;++x) {
        value[x]=price[x];
        // At least h - absent[x] selected clique vertices must meet x.
        credit[x]=price[x]-scale*size_[x]*std::max(0,h-absent[x]);
        if(credit[x]>0)pool.a[pool.len++]=x;
    }
    std::sort(pool.a,pool.a+pool.len,[](int i,int j){return credit[i]!=credit[j]?credit[i]>credit[j]:i<j;});
    visit(pool,0);
    std::cout<<h<<" "<<count_nodes<<"\n";
}
