// For each translation, find the most live sites in an exact matching rectangle.
// Input per ship is u_origin v_origin width height, then rows of . and *.
#include <algorithm>
#include <iostream>
#include <string>
#include <tuple>
#include <vector>

struct Grid {
    int u, v, w, h;
    std::vector<std::string> rows;
    bool read() {
        if (!(std::cin >> u >> v >> w >> h) || w <= 0 || h <= 0) return false;
        rows.resize(h);
        for (auto &row : rows)
            if (!(std::cin >> row) || int(row.size()) != w) return false;
        return true;
    }
};

int main() {
    Grid a, b;
    if (!a.read() || !b.read()) return 1;
    std::vector<std::vector<int>> sum(a.h+1, std::vector<int>(a.w+1));
    for (int y=0; y<a.h; ++y)
        for (int x=0; x<a.w; ++x)
            sum[y+1][x+1] = sum[y+1][x]+sum[y][x+1]-sum[y][x]+(a.rows[y][x]=='*');

    for (int dy=1-a.h; dy<b.h; ++dy) for (int dx=1-a.w; dx<b.w; ++dx) {
        int left = std::max(0,-dx), right = std::min(a.w,b.w-dx);
        std::vector<int> height(a.w);
        std::vector<std::pair<int,int>> stack;
        std::tuple<int,int,int,int,int> best{};
        for (int y=std::max(0,-dy); y<std::min(a.h,b.h-dy); ++y) {
            // Histogram of consecutive equal cells ending at this row.
            // Any matching rectangle can be expanded to a maximal one
            // without losing live sites. The sentinel flushes every row.
            for (int x=left; x<=right; ++x) {
                int h = 0;
                if (x != right)
                    h = height[x] = a.rows[y][x]==b.rows[y+dy][x+dx] ? height[x]+1 : 0;
                int start = x;
                while (!stack.empty() && stack.back().second > h) {
                    auto [i,H] = stack.back();
                    stack.pop_back();
                    start = i;
                    int z = y+1;
                    int n = sum[z][x]-sum[z-H][x]-sum[z][i]+sum[z-H][i];
                    best = std::max(best,std::make_tuple(n,i+a.u,z-H+a.v,x-i,H));
                }
                if (h && (stack.empty() || stack.back().second<h))
                    stack.emplace_back(start,h);
            }
        }
        auto [n,x,y,w,h] = best;
        if (n>=15)
            std::cout<<n<<" "<<x<<" "<<y<<" "<<w<<" "<<h<<" "<<dx+b.u-a.u<<" "<<dy+b.v-a.v<<"\n";
    }
}
