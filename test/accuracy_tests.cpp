// Tests the accuracy of the approximations, by comparing calculations with orbits
// at full precision.

#include "fractal_calculation.hpp"
#include "mandelbrot.hpp"
#include "orbit.hpp"

#undef NDEBUG
#include <atomic>
#include <cassert>
#include <chrono>
#include <cmath>
#include <iostream>
#include <sstream>
#include <thread>
#include <vector>

using namespace std::literals::chrono_literals;

namespace {
template <typename Fn> void for_each_point(int size, Fn fn) {
  std::atomic<int> next = 0;
  std::vector<std::thread> threads;
  for (int t = 0; t < 4; ++t)
    threads.emplace_back([&] {
      for (int i; (i = next++) < size * size;)
        fn(i, i % size, i / size);
    });
  for (auto &t : threads)
    t.join();
}

// Calculates the same value as the fractal, without any approximations
template <int N, int Precision>
double exact_depth(const fractals::view_coords &coords, int size, int x,
                   int y) {
  using Real = numbers::high_precision_real<Precision>;
  auto [cx, cy] = coords.map_point(size, size, x, y);
  auto orbit =
      mandelbrot::make_basic_orbit<mandelbrot::mandelbrot_calculation<N>>(
          std::complex<Real>{Real{cx}, Real{cy}});
  for (int i = 0;; ++i, ++orbit) {
    const std::complex<double> z{(*orbit).real().to_double(),
                                 (*orbit).imag().to_double()};
    const double norm = numbers::norm(z);
    if (norm > 65536)
      return i + 1 - std::log2(std::log2(norm)) / std::log2(N);
    if (i >= coords.max_iterations)
      return 0;
  }
}

struct location {
  const char *name, *x, *y, *r;
  int max_iterations;
};

// Counts the points that are different to the exact values
int count_wrong(const fractals::fractal_calculation &calculation, int size,
                const std::vector<double> &expected) {
  std::atomic<int> wrong = 0;
  for_each_point(size, [&](int i, int x, int y) {
    if (!(std::abs(calculation.calculate(x, y) - expected[i]) <= 0.01))
      ++wrong;
  });
  return wrong;
}

// `size` is the number of pixels across the image. `max_wrong` allows for
// chaotic points, which are sensitive to rounding.
template <int N, int Precision = 256>
void test(const fractals::fractal &fractal, const location &l, int size,
          double max_wrong) {
  fractals::view_coords coords;
  std::stringstream(l.x) >> coords.x;
  std::stringstream(l.y) >> coords.y;
  std::stringstream(l.r) >> coords.r;
  coords.max_iterations = l.max_iterations;

  std::atomic<bool> stop = false;
  auto factory = fractal.create();

  auto test_view = [&](const char *description) {
    std::vector<double> expected(size * size);
    for_each_point(size, [&](int i, int x, int y) {
      expected[i] = exact_depth<N, Precision>(coords, size, x, y);
    });
    auto calculation = factory->create(coords, size, size, stop);
    const int wrong1 = count_wrong(*calculation, size, expected);
    // By now, the reference orbit has usually been replaced
    std::this_thread::sleep_for(100ms);
    const int wrong2 = count_wrong(*calculation, size, expected);
    std::cout << l.name << description << ": " << wrong1 << " and " << wrong2
              << " wrong of " << size * size << std::endl;
    assert(wrong1 <= max_wrong * size * size);
    assert(wrong2 <= max_wrong * size * size);
  };

  test_view("");

  // Start with the reference orbit of the previous view
  auto r = coords.r;
  coords.x += r;
  coords.r = r + r;
  if (Precision == 256)
    test_view(" (moved)");
}
} // namespace

int main() {
  test<2>(
      mandelbrot_fractal,
      {"Hairball",
       "-1.40457941630922535178",
       "-0.00066024881388888169",
       "7.126e-18", 3259},
      30, 0.05);
  test<2>(
      mandelbrot_fractal,
      {"Mech",
       "-0.56973917805030907432381",
       "0.63573327481760540268984",
       "3.426e-20", 12292},
      30, 0.05);
  test<2>(
      mandelbrot_fractal,
      {"Swirls",
       "-0.46535212402487444298582695279197932396",
       "-0.55030230775285487965251552923883719052",
       "5.247e-35", 18126},
      30, 0.05);
  test<2>(
      mandelbrot_fractal,
      {"Firetrap",
       "-0.654651981331164008096166504484595007048403287",
       "-0.447393878921614142990693407207208085554169980",
       "2.923e-42", 17430},
      30, 0.05);
  test<3>(
      mandelbrot3_fractal,
      {"Cubic Julia 2",
       "-0.635435620529585421380123572598578",
       "0.499997157502203682410015621720078",
       "9.517e-31", 50767},
      30, 0.05);
  test<7>(
      mandelbrot7_fractal,
      {"Butterfly",
       "-0.721465074259124706809952",
       "0.564298230516405103726782",
       "3.661e-21", 77565},
      30, 0.05);

  // Deltas are too small for a double
  test<2, 2560>(
      mandelbrot_fractal,
      {"Cornflowers",
       "0.456731874485676138914320465894655201516553947280338575609414"
       "87216636045571246579107220145444034583439516925592595186842618"
       "45605341686305122392485886031790031036130752428744511521646556"
       "16721547995726468900765507048187831082622121782902520810836998"
       "12165619932048425298169202906372717106550116055593294832266250"
       "56904828713772573362288954924366011907395355820164405366807845"
       "47896636656978086570941777385280864607573840606698806268245948"
       "78507312211097080440882287003536186220555123711559093642757944"
       "51233593629063711339501526011801758437519300399188875351024261"
       "18655463741898843292253086686996083986595974104677012614013415"
       "35660516016818121713427367901209626075673370345302116249290650"
       "1865210078968191425220649765940937809635452101860778667",
       "0.385631480349923740301760397592510267976139279205955102505310"
       "98292010874804787791441745852241798962232068770594740987613450"
       "91092440053603018808012390193791314888565466677914192327620687"
       "81987535816794360269998957082182425260154219053652659224207963"
       "40476906581040601517484682755353968192093163976559663071003522"
       "62991081696836815796321858811809128807909596294536584289004915"
       "20657516291698589443583344841430898482642152675975607983426715"
       "27993057251990906845331765826765422639875117482521008098580060"
       "28315156219191024589322986389566785685890440277373211763063028"
       "31441421728605210086659252262175740193722923451281180161073973"
       "72735901485217287573035988370672582632728433267022820306024884"
       "3028927513034828508852861402491533430966997523346726205",
       "1.277e-732", 21464},
      8, 0);

  // The reference orbit is also too small for a double, when it returns to 0
  test<2, 4096>(
      mandelbrot_fractal,
      {"Magnum Opus Ex",
       "-1.47979627090176002442527993477041152564555105443259951790980"
       "76328242862544039075945268884660999628050229751964725497716818"
       "31234491695559852583955204986197762293872769474806903995564259"
       "04066756859977009411263793785708219875610509744561935075696679"
       "37931144674320329377993465740144619572026488907382726758104299"
       "28192557139660619600296009564885280394001101360257346740494235"
       "03781537254029386762974344877408936287464895271483783475726166"
       "96479155070553056741269846567113187869309530709506083704618952"
       "19919337664617433737293352968231749583061758258422599662604722"
       "09800000031466611602743601117589499321130906815916277367920745"
       "08141555030836148272902213632440890171948598870366036119178098"
       "16800212447293119967557597851563066664929812719639801868841093"
       "52220109838808069083520140110777590742491606605885319698634345"
       "18905762067484478748868928548778376772438405496400757729996218"
       "30901631124562599208718790588491784049700616627605181650170566"
       "5425555290511990241",
       "-0.00119944395281344774628197323337446844456031411413253836203"
       "75692056574222167395645214711191076264533309963650679870881466"
       "63639996715939831819152248618042255824652268918299630897525386"
       "63802942870647392089835850619549479809217517094705650800512589"
       "81884554765133419312569632099457685179999650016670762993336446"
       "84423677803421525767262584878869446028206903966564433218075051"
       "02112291679480014093584294578224083185257286745793076460273084"
       "87673214350326307950188279884353995019301464652536433246988196"
       "26072050948659258653511129505375425645487770269836685433774043"
       "13762203616920738551675217623124160274397659597207560332040800"
       "63897947492796559163545415397827454620231617310642320676741985"
       "49286361618303087153045942207147851253894840762493307442181404"
       "21116717492818625442441337675823408467787175702911717213479437"
       "94724343146961916816182641403228394362447643718567728423739369"
       "69861577709408726036547469130011417964191068834221715324766522"
       "5738231917222640683",
       "9.5e-944", 400000},
      2, 0);
}
