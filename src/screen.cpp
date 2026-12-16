#include <algorithm>
#include <array>
#include <bitset>
#include <cmath>
#include <iostream>
#include <map>
#include <numeric>
#include <random>
#include <set>
#include <vector>
#include <omp.h>
using namespace std;

using Point = pair<int,int>;
using Shape = vector<Point>;
using Faces = array<int,4>;
using Contacts = array<array<int,16>,4>;
double prob = 0.44;
double target = 1-prob;
int size_of(int mask) { return __builtin_popcount(mask); }
int first(int mask) { return __builtin_ctz(mask); }
Point operator+(Point left, Point right) { return {left.first+right.first,left.second+right.second}; }
Point operator-(Point left, Point right) { return {left.first-right.first,left.second-right.second}; }
int det(Point left, Point right) { return left.first*right.second-left.second*right.first; }
int norm(Point point) { return max(abs(point.first),abs(point.second)); }
int image(int mask,const array<int,16>& row) {
    int result=0;
    for (;mask;mask&=mask-1) result|=row[first(mask)];
    return result;
}

struct Lattice {
    Point east,north;
    int area() const { return abs(det(east,north)); }
    int residue(Point point) const {
        int modulus=area();
        return (det(east,point)%modulus+modulus)%modulus*modulus+(det(north,point)%modulus+modulus)%modulus;
    }
};

struct CoreLaw {
    array<int,16> adjacency{};
    int count;
    vector<int> component,largest;
    vector<double> weights;
    explicit CoreLaw(const Shape& sites):count(sites.size()) {
        for(int src=0;src<count;src++) for(int dst=0;dst<count;dst++)
            if(norm(sites[src]-sites[dst])==1) adjacency[src]|=1<<dst;
    }
    int flood(int mask,int start=0) const {
        int cluster=start?start:mask&-mask,front=cluster;
        while(front) {
            front=image(front,adjacency)&mask&~cluster;
            cluster|=front;
        }
        return cluster;
    }
    void build() {
        if(!weights.empty()) return;
        int limit=1<<count;
        component.resize(limit); largest.resize(limit); weights.resize(limit);
        double mass[17];
        for(int num=0;num<=count;num++) mass[num]=pow(prob,num)*pow(target,count-num);
        for(int mask=1;mask<limit;mask++) {
            int head=component[mask]=flood(mask),tail=largest[mask^head];
            largest[mask]=size_of(head)>=size_of(tail)?head:tail;
            weights[mask]=mass[size_of(mask)];
        }
    }
    bool admissible(int ports) const {
        int num=0,interior=((1<<count)-1)^ports;
        for(int subset=ports;subset;subset=(subset-1)&ports) {
            int cluster=subset&-subset,front=cluster;
            while(front) {
                front=image(front,adjacency)&(subset|interior)&~cluster;
                cluster|=front;
            }
            if((cluster&ports)==subset && ++num>24) return false;
        }
        return true;
    }
};

struct Stats {
    long long shapes=0,portsets=0,laws=0,passed=0,projected=0;
    double best=-1;
};

bool path_bound(const CoreLaw& law,int ports,const Faces& faces,const Contacts& contacts,bool optimistic) {
    int all=(1<<law.count)-1,random=optimistic?ports:all;
    double mass[17],cap[7];
    for(int num=0;num<=size_of(random);num++) mass[num]=pow(prob,num)*pow(target,size_of(random)-num);
    for(int num=0;num<=6;num++) cap[num]=min(1.,(1-pow(target,num))/target);
    for(int dir=0;dir<4;dir++) {
        double total=0;
        for(int mask=random;mask;mask=(mask-1)&random) {
            int seeds=mask&faces[dir^2],best=0;
            while(seeds) {
                int cluster=law.flood(mask|(all^random),seeds&-seeds);
                best=max(best,size_of(image(cluster&ports,contacts[dir])&ports));
                if(best>=2) break;
                seeds&=~cluster;
            }
            total+=mass[size_of(mask)]*cap[best];
        }
        if(total<target-1e-10) return false;
    }
    return true;
}

bool straight_possible(int ports,const Faces& faces,const Contacts& contacts) {
    static thread_local double powers[17]={};
    if(!powers[0]) for(int num=0;num<=16;num++) powers[num]=pow(target,num);
    for(int dir=0;dir<2;dir++) {
        int left=faces[dir],right=faces[dir+2];
        if(1-powers[size_of(left)]-powers[size_of(right)]+powers[size_of(left|right)]<target-1e-10) return false;
    }
    for(int dir=0;dir<4;dir++) {
        int back=faces[dir^2],front=faces[dir],both=back|front;
        double mass[7]={};
        for(int mask=both;mask;mask=(mask-1)&both) if(mask&back) {
            int neighbors=size_of(image(mask,contacts[dir])&ports);
            mass[neighbors]+=pow(prob,size_of(mask))*powers[size_of(both^mask)];
        }
        double remaining=target,hit=0;
        for(int num=6;num>0 && remaining>0;num--) {
            double take=min(remaining,mass[num]);
            remaining-=take;
            hit+=take*(1-powers[num]);
        }
        if(hit<target*target-1e-10) return false;
    }
    return true;
}

void emit(const Lattice& lattice,const Shape& sites,const Faces& faces,bool largest,double score,bool passed) {
    #pragma omp critical
    {
        cout<<(passed?"PASS ":"RANK ")<<score<<' '<<lattice.east.first<<' '<<lattice.east.second<<' '
            <<lattice.north.first<<' '<<lattice.north.second<<' '<<largest;
        for(int face:faces) cout<<' '<<face;
        for(auto [horizontal,vertical]:sites) cout<<' '<<horizontal<<' '<<vertical;
        cout<<endl;
    }
}

void evaluate(const Lattice& lattice,const Shape& sites,const Contacts& contacts,CoreLaw& law,
              int ports,Faces full,Stats& stats,bool largest) {
    law.build();
    {
        auto& core=largest?law.largest:law.component;
        vector<double> weights(1<<sites.size());
        for(int mask=1;mask<(int)core.size();mask++) weights[core[mask]&ports]+=law.weights[mask];
        vector<pair<int,double>> types;
        for(int mask=ports;mask;mask=(mask-1)&ports) if(weights[mask]) types.emplace_back(mask,weights[mask]);
        stats.laws++;
        auto active=[&](int subset) {
            double total=0;
            for(auto [mask,mass]:types) if(mask&subset) total+=mass;
            return total;
        };
        bool reject=false;
        for(int face:full) if(active(face)<target-1e-10) reject=true;
        if(reject) return;
        array<array<double,24>,4> hit{};
        for(int dir=0;dir<4;dir++) for(int idx=0;idx<(int)types.size();idx++)
            hit[dir][idx]=active(image(types[idx].first,contacts[dir])&ports);
        array<vector<int>,4> choices;
        double upper=1;
        for(int back=0;back<4;back++) {
            double best=-1;
            for(int face=full[back];face;face=(face-1)&full[back]) {
                double total=active(face);
                if(total<target-1e-10) continue;
                double worst=1;
                for(int subset=1;subset<16;subset++) if(!(subset&(1<<back))) {
                    double failure=0;
                    for(int idx=0;idx<(int)types.size();idx++) if(types[idx].first&face) {
                        double term=types[idx].second;
                        for(int bits=subset;bits;bits&=bits-1) term*=1-hit[first(bits)][idx];
                        failure+=term;
                    }
                    worst=min(worst,1-pow(failure/total,1.0/size_of(subset)));
                }
                best=max(best,worst);
                if(worst>=target-1e-10) choices[back].push_back(face);
            }
            upper=min(upper,best);
            if(upper<target-1e-10 && upper<=stats.best) break;
        }
        if(upper>stats.best) {
            stats.best=upper;
            emit(lattice,sites,full,largest,upper,false);
        }
        if(upper<target-1e-10) return;
        for(int east:choices[0]) for(int north:choices[1]) for(int west:choices[2]) for(int south:choices[3]) {
            Faces faces={east,north,west,south};
            if((east|north|west|south)!=ports) continue;
            bool possible=true;
            for(int dir=0;dir<4;dir++) if((image(faces[dir],contacts[dir])&faces[dir^2])!=faces[dir^2]) possible=false;
            if(possible) {
                stats.passed++;
                emit(lattice,sites,faces,largest,upper,true);
            }
        }
    }
}

struct Alternatives {
    vector<int> clusters;
    double mass;
};

bool viable(const vector<Alternatives>& options,int ports,Faces faces,const Contacts& contacts) {
    for(int dir=0;dir<4;dir++) {
        int back=faces[dir^2];
        map<int,double> hits;
        for(int mask=back;mask;mask=(mask-1)&back) {
            double total=0;
            for(auto& option:options) {
                for(int cluster:option.clusters) if(cluster&mask) {
                    total+=option.mass;
                    break;
                }
            }
            hits[mask]=total;
        }
        if(hits[back]<target-1e-9) return false;
        double upper=0;
        for(auto& option:options) {
            double best=0;
            for(int cluster:option.clusters) if(cluster&back) {
                int links=image(cluster&ports,contacts[dir])&ports;
                best=max(best,min(1.,hits[links]/target));
            }
            upper+=option.mass*best;
        }
        if(upper<target-1e-9) return false;
        bool feasible=false;
        for(int face=back;face;face=(face-1)&back) if(hits[face]>=target-1e-9) {
            double gain=0;
            for(auto& option:options) {
                double best=-1;
                for(int cluster:option.clusters) {
                    int links=image(cluster&ports,contacts[dir])&face;
                    best=max(best,(cluster&face)?hits[links]-target:0.);
                }
                gain+=option.mass*best;
            }
            if(gain>=-1e-9) { feasible=true; break; }
        }
        if(!feasible) return false;
    }
    return true;
}

void orders(const Lattice& lattice,const Shape& sites,const Contacts& contacts,CoreLaw& law,int ports,
            Faces faces,Stats& stats,bool largest,vector<int>& prefix) {
    vector<Alternatives> options;
    int undecided=0;
    for(int mask=1;mask<(1<<law.count);mask++) {
        Alternatives option{{},law.weights[mask]};
        int union_mask=0;
        for(int rest=mask;rest;) {
            int cluster=law.component[rest];
            rest^=cluster;
            if(largest && size_of(cluster)!=size_of(law.largest[mask])) continue;
            option.clusters.push_back(cluster);
            union_mask|=cluster;
        }
        for(int site:prefix) if(union_mask&(1<<site)) {
            option.clusters={law.flood(mask,1<<site)};
            break;
        }
        if(option.clusters.size()>1) undecided|=union_mask;
        options.push_back(move(option));
    }
    if(!viable(options,ports,faces,contacts)) return;
    if(undecided) {
        for(int bits=undecided;bits;bits&=bits-1) {
            prefix.push_back(first(bits));
            orders(lattice,sites,contacts,law,ports,faces,stats,largest,prefix);
            prefix.pop_back();
        }
        return;
    }
    vector<int> order=prefix;
    for(int site=0;site<law.count;site++) if(find(order.begin(),order.end(),site)==order.end()) order.push_back(site);
    Shape sorted;
    Contacts links{};
    Faces sides{};
    int selected=0;
    for(int src=0;src<law.count;src++) {
        sorted.push_back(sites[order[src]]);
        if(ports&(1<<order[src])) selected|=1<<src;
        for(int dir=0;dir<4;dir++) {
            if(faces[dir]&(1<<order[src])) sides[dir]|=1<<src;
            for(int dst=0;dst<law.count;dst++) if(contacts[dir][order[src]]&(1<<order[dst])) links[dir][src]|=1<<dst;
        }
    }
    CoreLaw ordered(sorted);
    evaluate(lattice,sorted,links,ordered,selected,sides,stats,largest);
}

void screen(const Lattice& lattice,const Shape& sites,Stats& stats) {
    int count=sites.size();
    Contacts contacts{};
    int all=0;
    for(int dir=0;dir<2;dir++) {
        Point shift=dir?lattice.north:lattice.east;
        int left=0,right=0;
        for(int src=0;src<count;src++) for(int dst=0;dst<count;dst++) if(norm(sites[src]-sites[dst]-shift)==1) {
            contacts[dir][src]|=1<<dst;
            contacts[dir+2][dst]|=1<<src;
            left|=1<<src; right|=1<<dst;
        }
        if(size_of(left)<2||size_of(right)<2) return;
        all|=left|right;
    }
    CoreLaw law(sites);
    if(law.flood((1<<count)-1)!=(1<<count)-1) return;
    stats.shapes++;
    for(int ports=all;ports;ports=(ports-1)&all) {
        if(size_of(ports)>6) continue;
        Faces faces{};
        int used=0;
        for(int dir=0;dir<4;dir++) {
            faces[dir]=image(ports,contacts[dir^2])&ports;
            if(size_of(faces[dir])<2) break;
            used|=faces[dir];
        }
        if(size_of(faces[3])<2||used!=ports||!straight_possible(ports,faces,contacts)||!law.admissible(ports)) continue;
        stats.portsets++;
        if(!path_bound(law,ports,faces,contacts,true)) continue;
        stats.projected++;
        if(!path_bound(law,ports,faces,contacts,false)) continue;
        law.build();
        vector<int> prefix;
        for(bool largest:{true,false}) orders(lattice,sites,contacts,law,ports,faces,stats,largest,prefix);
    }
}

vector<Lattice> lattices(int maxarea) {
    vector<Lattice> options;
    for(int width=1;width<=maxarea;width++) for(int skew=0;skew<=width;skew++)
    for(int offset=-width;offset<=width;offset++) for(int height=-width;height<=width;height++) {
        Lattice lattice{{width,skew},{offset,height}};
        if(det(lattice.east,lattice.north)>=2 && lattice.area()<=maxarea) options.push_back(lattice);
    }
    return options;
}

void explore(Lattice lattice,mt19937& random,int trials,Stats& stats) {
    int area=lattice.area();
    uniform_real_distribution<double> uniform(0,1);
    for(int trial=0;trial<trials;trial++) {
        double centerx=uniform(random),centery=uniform(random),aspect=exp(3*uniform(random)-1.5);
        double shear=2*uniform(random)-1,noise=trial%4?uniform(random)*2:0;
        vector<pair<double,Point>> ranked;
        int radius=min(area,6);
        for(int horizontal=-radius;horizontal<=radius;horizontal++) for(int vertical=-radius;vertical<=radius;vertical++) {
            Point site={horizontal,vertical};
            double dx=horizontal-centerx,dy=vertical-centery;
            double cost=pow(dx+shear*dy,2)*aspect+dy*dy/aspect+noise*uniform(random);
            ranked.emplace_back(cost,site);
        }
        Shape sites;
        sort(ranked.begin(),ranked.end());
        set<int> used;
        for(auto& entry:ranked) {
            if(used.insert(lattice.residue(entry.second)).second) sites.push_back(entry.second);
            if((int)sites.size()==min(area,16)) break;
        }
        shuffle(sites.begin(),sites.end(),random);
        if(trial%3==2 && sites.size()>3) sites.resize(3+random()%(sites.size()-3));
        if(sites.size()>=3) screen(lattice,sites,stats);
    }
}

struct Animals {
    static constexpr int stride=35,origin=17;
    Lattice lattice;
    Stats& stats;
    int limit,minimum;
    Shape sites;
    array<unsigned long long,700> residues{};
    array<bool,700> seen{};
    array<int,145> frontier{};
    Animals(Lattice grid,Stats& results,int upper,int lower):lattice(grid),stats(results),limit(upper),minimum(lower) {
        map<int,int> labels;
        for(int pos=origin;pos<700;pos++) {
            int key=lattice.residue({pos/stride,pos%stride-origin});
            int next=labels.size();
            residues[pos]=1ULL<<labels.emplace(key,next).first->second;
        }
        sites.reserve(16);
        sites.emplace_back(0,0);
        visit(origin,0,0,residues[origin]);
    }
    void visit(int center,int begin,int end,unsigned long long occupied) {
        if((int)sites.size()>=minimum) screen(lattice,sites,stats);
        if((int)sites.size()==limit) return;
        int old=end;
        for(int step:{-stride-1,-stride,-stride+1,-1,1,stride-1,stride,stride+1}) {
            int pos=center+step;
            if(pos<=origin||seen[pos]||(occupied&residues[pos])) continue;
            seen[pos]=true;
            frontier[end++]=pos;
        }
        for(int idx=begin;idx<end;idx++) {
            int pos=frontier[idx];
            if(occupied&residues[pos]) continue;
            sites.emplace_back(pos/stride,pos%stride-origin);
            visit(pos,idx+1,end,occupied|residues[pos]);
            sites.pop_back();
        }
        for(int idx=old;idx<end;idx++) seen[frontier[idx]]=false;
    }
};

int main(int argc,char** argv) {
    int seed=stoi(argv[1]),trials=stoi(argv[2]);
    if(argc>3) prob=stod(argv[3]);
    target=1-prob;
    int minimum=argc>4?stoi(argv[4]):2;
    int low=argc>5?stoi(argv[5]):2,high=argc>6?stoi(argv[6]):16;
    if(high>64 || low<2 || trials < -16) return 2;
    auto options=lattices(high);
    mt19937 generator(seed);
    shuffle(options.begin(),options.end(),generator);
    #pragma omp parallel num_threads(20)
    {
        Stats stats;
        mt19937 random(seed*37u+omp_get_thread_num());
        #pragma omp for schedule(dynamic,1)
        for(int idx=0;idx<(int)options.size();idx++) {
            auto lattice=options[idx];
            if(lattice.area()<low || norm(lattice.east)>16) continue;
            if(trials<0) {
                int limit=min(-trials,lattice.area());
                if(norm(lattice.east)>limit||limit<minimum) continue;
                Animals search(lattice,stats,limit,minimum);
            } else if(norm(lattice.east)<=7 || seed%4==0) {
                random.seed(seed*37u+idx);
                explore(lattice,random,trials,stats);
            }
        }
        #pragma omp critical
        cerr<<"STATS "<<stats.shapes<<' '<<stats.portsets<<' '<<stats.laws<<' '<<stats.passed<<' '<<stats.projected<<endl;
    }
}
