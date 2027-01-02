#include "charge.hpp"
#include <charconv>
#include <set>

int main(int argc, char **argv) try {
    CHECK(argc > 1);
    std::set<int> widths;
    for (int i = 1; i < argc; i++) {
        std::string s = argv[i];
        int k = -1;
        auto r = std::from_chars(s.data(), s.data() + s.size(), k);
        CHECK(r.ec == std::errc{} && r.ptr == s.data() + s.size() && 0 <= k && k <= 1000000);
        CHECK(widths.insert(k).second);
    }
    make();
    const auto g = build();
    const auto tail = terminal();
    for (int k : widths) {
        widthppm = k;
        cerr << "Rate width in millionths " << k << endl;
        L a;
        auto b = calc(g, tail, a);
        std::ofstream out("bound-" + std::to_string(k) + ".tsv");
        CHECK(out);
        show(out, b, a);
        out.close();
        CHECK(out);
    }
    return 0;
} catch (const std::exception &e) {
    cerr << e.what() << endl;
    return 1;
}
