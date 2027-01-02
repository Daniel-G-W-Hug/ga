// The example of ga_tutorial.pdf as one program.

#include <fmt/format.h>

#include "ga/ga_ega.hpp"
#include "ga/ga_pga.hpp"

using namespace hd::ga;
using namespace hd::ga::ega;
using namespace hd::ga::pga;

int main()
{
    // the edges: vectors of the plane (EGA2D)
    vec2d const a{2, 1}, b{2, 4};
    fmt::println("wdg(a, b)    {}", wdg(a, b)); // twice the area
    fmt::println("a * b        {}", a * b);
    fmt::println("b onto a     {:.4g}", project_onto(b, a));
    auto const R = get_rotor(e12_2d, deg2rad(90));
    fmt::println("a turned     {:.4g}", rotate(a, R));

    // the corners: points of the plane (PGA2DP)
    point2dp const A{1, 1, 1}, B{3, 2, 1}, C{3, 5, 1};
    auto const L = join(A, B);
    auto const G = meet(join(A, B + C), join(B, C + A)); // the medians
    fmt::println("line AB      {}", L);
    fmt::println("centroid     {:.4g}", unitize(G));
    fmt::println("C from AB    {:.4g}", wdg(C, unitize(L)));
    fmt::println("foot of C    {:.4g}", project_onto(C, L));

    // turned by 90 degrees about B, then shifted by (2, 0)
    auto const M = rgpr(get_motor(vec2dp{2, 0, 0}), get_motor(B, deg2rad(90)));
    fmt::println("C moved      {:.4g}", move2dp(C, M));
    fmt::println("center       {:.4g}", unitize(gr1(M)));

    // tilted in space (PGA3DP), and a line through it
    point3dp const As{1, 1, 0, 1}, Bs{3, 2, 0, 1}, Cs{3, 5, 3, 1};
    point3dp const P{3, 1, 1, 1}, Q{-1, 5, -1, 1};
    auto const E = join(join(As, Bs), Cs);
    fmt::println("plane        {}", E);
    fmt::println("line meets   {:.4g}", unitize(meet(join(P, Q), E)));
}
