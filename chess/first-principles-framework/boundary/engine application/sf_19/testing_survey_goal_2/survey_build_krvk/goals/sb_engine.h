// A piece, not a goal file by itself. Asking the engine under test, and the details of
// the machine. Carried over from the survey of 29 November.

#ifndef SB_ENGINE_H_INCLUDED
#define SB_ENGINE_H_INCLUDED

#include <chrono>
#include <cstdint>
#include <ctime>
#include <fstream>
#include <functional>
#include <sstream>
#include <string>
#include <thread>

#include <sys/utsname.h>
#ifdef __APPLE__
    #include <sys/sysctl.h>
#endif

#include "engine.h"
#include "misc.h"
#include "search.h"
#include "thread.h"

namespace sb {

using namespace Stockfish;

// The master's choose point hands in the move the engine settled on
inline Move chosen = Move::none();

inline double milliseconds() {
    return std::chrono::duration<double, std::milli>(
             std::chrono::steady_clock::now().time_since_epoch())
      .count();
}

inline void say(const std::string& text) { sync_cout << "info string survey: " << text << sync_endl; }

inline std::string option(Engine& engine, const char* name) {
    return std::string(engine.get_options()[name]);
}

inline int number_option(Engine& engine, const char* name) {
    return int(engine.get_options()[name]);
}

inline void set_option(Engine& engine, const std::string& name, const std::string& value) {
    std::istringstream is("name " + name + " value " + value);
    engine.get_options().setoption(is);
}

// Settings the survey needs, put back afterwards. Search output is silenced.
class Quiet {
   public:
    explicit Quiet(Engine& e) :
        engine(e),
        threads(std::to_string(number_option(e, "Threads"))),
        probeLimit(std::to_string(number_option(e, "SyzygyProbeLimit"))),
        multiPv(std::to_string(number_option(e, "MultiPV"))),
        updates(e.updateContext),
        verify(e.onVerifyNetwork) {
        set_option(e, "Threads", "1");
        set_option(e, "SyzygyProbeLimit", "0");
        set_option(e, "MultiPV", "1");
        e.set_on_update_no_moves([](const auto&) {});
        e.set_on_update_full([](const auto&) {});
        e.set_on_iter([](const auto&) {});
        e.set_on_bestmove([](std::string_view, std::string_view) {});
        e.set_on_verify_network([](std::string_view) {});
    }
    ~Quiet() {
        engine.wait_for_search_finished();
        engine.updateContext   = updates;
        engine.onVerifyNetwork = verify;
        set_option(engine, "Threads", threads);
        set_option(engine, "SyzygyProbeLimit", probeLimit);
        set_option(engine, "MultiPV", multiPv);
    }

   private:
    Engine&                               engine;
    std::string                           threads, probeLimit, multiPv;
    Search::SearchManager::UpdateContext  updates;
    std::function<void(std::string_view)> verify;
};

struct Answer {
    Move          move;
    std::uint64_t nodes;
    bool          usedTables;
};

// The engine under test, asked about one board state with nothing carried over
inline Answer ask(Engine& engine, const std::string& position, std::uint64_t nodes) {
    engine.wait_for_search_finished();

    // The two parts of the engine's own clearing that hold search memory.
    // (search_clear also reopens the table files, which holds none.)
    engine.tt.clear(engine.threads);
    engine.threads.clear();

    engine.set_position(position, {});

    Search::LimitsType limits;
    limits.startTime = now();
    limits.nodes     = nodes;

    chosen = Move::none();
    engine.go(limits);
    engine.wait_for_search_finished();

    const auto& worker = *engine.threads.main_thread()->worker;
    return {chosen, engine.threads.nodes_searched(),
            worker.tbConfig.rootInTB || engine.threads.tb_hits() > 0};
}

inline std::string machine() {
    std::string out;
    utsname     u;
    if (uname(&u) == 0)
        out = std::string(u.sysname) + " " + u.release + " " + u.machine;

#ifdef __APPLE__
    char   brand[256] = {};
    size_t size       = sizeof brand - 1;
    if (sysctlbyname("machdep.cpu.brand_string", brand, &size, nullptr, 0) == 0)
        out += std::string(", ") + brand;
#else
    std::ifstream info("/proc/cpuinfo");
    for (std::string line; std::getline(info, line);)
        if (line.rfind("model name", 0) == 0)
        {
            out += "," + line.substr(line.find(':') + 1);
            break;
        }
#endif
    return out + ", " + std::to_string(std::thread::hardware_concurrency()) + " cores";
}

inline std::string stamp_of_now(const char* format) {
    const std::time_t t = std::time(nullptr);
    char              text[64];
    std::strftime(text, sizeof text, format, std::localtime(&t));
    return text;
}

}  // namespace sb

#endif  // #ifndef SB_ENGINE_H_INCLUDED
