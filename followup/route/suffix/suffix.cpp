// Enumerate optimal parent partitions at K=2,3,4. Adapted from isolation/exact4.cpp.
// The supplied threshold must be the optimum + 1. Reject a lower value.
#include <algorithm>
#include <cstdio>
#include <cstdlib>
#include <vector>

constexpr int N = 200; // At most 199 contracted blocks.
int n, bound, piece, count, depth, weight[N][N], anchor[N], degree[N], order[N], label[N];
long long nodes=0, frontier=0;
struct Rule {
    int positive;
    std::vector<int> members;
};
std::vector<Rule> rules;
std::vector<int> involves[N];

// The first 'positive' blocks, if all in h, require at least one further
// block on the same list in h. Only reject a fully assigned contradiction.
bool possible(int t) {
    for (int z: involves[t]) {
        const auto &r=rules[z];
        int h=label[r.members[0]];
        if (h<0) continue;
        bool contradiction=true;
        for (int j=1; j<int(r.members.size()); ++j) {
            int g=label[r.members[j]];
            if (g<0 || ((g==h)!=(j<r.positive))) { contradiction=false; break; }
        }
        if (contradiction) return false;
    }
    return true;
}


// If moving t into dst cannot violate any still possible rule, we can use dominance.
// Violations require all positives to be in h, all negatives elsewhere.
bool movable(int t,int dst) {
    for(int z:involves[t]) {
        const auto&r=rules[z];
        int h=-1; bool positive=false, moot=false;
        for(int j=0;j<r.positive;++j) {
            int v=r.members[j], g=(v==t?dst:label[v]);
            if(v==t)positive=true;
            if(g<0)continue;
            if(h<0)h=g;
            else if(h!=g){moot=true;break;}
        }
        if(!positive && h==dst) moot=true;
        if(moot)continue;
        if(h<0)return false;
        for(int j=r.positive;j<(int)r.members.size();++j)
            if(label[r.members[j]]==h){moot=true;break;}
        if(!moot)return false;
    }
    return true;
}

template<int K> struct Search {
    int cost[N][K]={};
    static void choose(const int *p, int &best, int &low, int &gap) {
        best=0;
        for(int j=1;j<K;++j) if(p[j]<p[best]) best=j;
        low=p[best]; gap=1000000;
        for(int j=0;j<K;++j) if(j!=best) gap=std::min(gap,p[j]-low);
    }

    void visit(int len, int paid, int used) {
        // The remaining decisions up to depth (including the order in
        // which skipped subtrees are reached) are identical for all pieces.
        if (n-len==depth && frontier++ % count != piece) return;
        ++nodes;
        if (paid>=bound) return;
        if (!len) {
            if (paid+1!=bound) { std::fprintf(stderr,"smaller cost %d\n",paid); std::exit(3); }
            for(int i=0;i<n;++i) std::putchar('0'+label[i]);
            std::puts("");

            return;
        }
        int pref[N], low[N], gap[N], h[K]={}, lower=paid, anchors=0;
        for (int i=0;i<len;++i) {
            int v=order[i];
            choose(cost[v],pref[v],low[v],gap[v]);
            lower+=low[v];
            if(lower>=bound) return;
            if(anchor[v]) {
                ++anchors;
                int g=0;
                for(int a=1;a<K;++a)
                    if(cost[v][a]+h[a]<cost[v][g]+h[g]) g=a;
                ++h[g]; // Any h is valid; this is a heuristic for its value.
            }
        }
        int slack=bound-1-lower, pick=-1, largest=-1;
        for(int i=0;i<len;++i) {
            int t=order[i];
            // Moving a vertex used by a rule could invalidate that rule.
            // Strict improvement only. Do not discard tied assignments.
            if(gap[t]>degree[t] && degree[t]>largest && movable(t,pref[t])) {
                pick=i; largest=degree[t];
            }
        }
        if(pick<0) {
            int remaining=slack;
            if(anchors>1) {
                // m(m-1)/2 >= h*m-h(h+1)/2 for integral m,h.
                for(int g=0;g<K;++g) remaining+=h[g]*(h[g]+1)/2;
                for(int i=0;i<len;++i) {
                    int t=order[i];
                    if(!anchor[t]) continue;
                    int v[K], best;
                    for(int g=0;g<K;++g) v[g]=cost[t][g]+h[g];
                    choose(v,pref[t],best,gap[t]);
                    remaining-=best-low[t];
                }
                if(remaining<0) return;
            }
            // usedgap[t] bounds how much of any one alternative at t has been charged.
            int usedgap[N]={};
            unsigned char pool[K][N]; int sizes[K]={};
            for(int i=0;i<len;++i) {
                int x=order[i],g=pref[x],keep=0;
                if(!gap[x])continue;
                for(int q=0;q<sizes[g];++q) {
                    int y=pool[g][q];
                    if(!(anchor[x]&&anchor[y])) { // never count a clique edge twice
                        int v=std::min(weight[x][y],std::min(gap[x],gap[y]));
                        gap[x]-=v; gap[y]-=v; usedgap[x]+=v;usedgap[y]+=v;
                        remaining-=v;
                        if(remaining<0) return;
                    }
                    if(gap[y])pool[g][keep++]=y;
                }
                if(gap[x])pool[g][keep++]=x;
                sizes[g]=keep;
            }
            // A rule that the preferred labels violate must consume a residual loss.
            const int *hprice=h;
            for(const auto&r:rules) {
                int v0=r.members[0], h=label[v0]>=0?label[v0]:pref[v0];
                // At least one positive must leave h or some negative enter h. We reserve
                // the smallest residual charge for this disjunction, never twice.
                int charge=1000000;
                for(int j=0;j<(int)r.members.size();++j) {
                    int v=r.members[j];
                    if(label[v]>=0){
                        if((label[v]==h)!=(j<r.positive)){charge=0;break;}
                    }else if(j<r.positive) {
                        if(pref[v]!=h){charge=0;break;}
                        charge=std::min(charge,gap[v]);
                    }else {
                        int delta=cost[v][h]-cost[v][pref[v]];
                        if(anchor[v] && anchors>1)delta+=hprice[h]-hprice[pref[v]];
                        charge=std::min(charge,delta-usedgap[v]);
                    }
                    if(charge<=0)break;
                }
                if(charge>0){
                    if((remaining-=charge)<0)return;
                    for(int v:r.members)if(label[v]<0){
                        usedgap[v]+=charge;
                        gap[v]=std::max(0,gap[v]-charge);
                    }
                }
            }
            // Departing now costs at least the unspent gap.
            for(int i=0;i<len;++i) {
                int t=order[i];
                if(gap[t]>remaining && degree[t]>largest){ pick=i; largest=degree[t]; }
            }
        }
        bool forced=pick>=0;
        if(!forced) {
            int best=-1000000;
            for(int i=0;i<len;++i) {
                int t=order[i], g,a,d;
                choose(cost[t],g,a,d);
                int score=degree[t]+std::min(3*d,2*degree[t])-(anchor[t]?500000:0);
                if(score>best){best=score;pick=i;}
            }
        }
        int t=order[pick];
        --len; std::swap(order[pick],order[len]);
        for(int i=0;i<len;++i) degree[order[i]]-=weight[t][order[i]];
        int begin=forced?pref[t]:0, end=forced?begin+1:std::min(used+1,K);
        for(int g=begin;g<end;++g) {
            if(cost[t][g]-low[t]>slack)continue;
            label[t]=g;
            if(possible(t)){
                for(int i=0;i<len;++i) cost[order[i]][g]+=weight[t][order[i]];
                visit(len,paid+cost[t][g],std::max(used,g+1));
                for(int i=0;i<len;++i) cost[order[i]][g]-=weight[t][order[i]];
            }
            label[t]=-1;
        }
        for(int i=0;i<len;++i) degree[order[i]]+=weight[t][order[i]];
        std::swap(order[pick],order[len]);
    }
};

static int read_number(int lo,int hi) {
    long long v;
    if(std::scanf("%lld",&v)!=1 || v<lo || v>hi) std::exit(2);
    return int(v);
}
int main() {
    n=read_number(1,N-1);
    int K=read_number(2,4);
    bound=read_number(1,100663); piece=read_number(0,9999);
    count=read_number(piece+1,10000); depth=read_number(0,n-1);
    int total=0;
    for(int i=0;i<n;++i) {
        order[i]=i;label[i]=-1;anchor[i]=read_number(0,1);
    }
    for(int i=0;i<n;++i) for(int j=0;j<n;++j) {
        int w=weight[i][j]=read_number(0,100662);
        if(i==j && w) return 2;
        if(j<i && (weight[j][i]!=w || (anchor[i]&&anchor[j]&&w!=1))) return 2;
        if(j<i && (total+=w)>100662) return 2;
        degree[i]+=w;
    }
    if(total!=100662)return 2;
    int nr=read_number(0,999);
    for(int z=0;z<nr;++z) {
        int a=read_number(1,n-1),b=read_number(a+1,n);
        Rule r{a,{}};
        for(int j=0;j<b;++j) {
            int v=read_number(0,n-1);
            if(std::find(r.members.begin(),r.members.end(),v)!=r.members.end())return 2;
            r.members.push_back(v); involves[v].push_back(z);
        }
        rules.push_back(r);
    }
    if(K==2) Search<2>().visit(n,0,0);
    if(K==3) Search<3>().visit(n,0,0);
    if(K==4) Search<4>().visit(n,0,0);
    std::printf("complete %d %d %lld %lld\n",piece,count,nodes,frontier);
}
