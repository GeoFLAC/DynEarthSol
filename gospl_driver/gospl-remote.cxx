#if defined(HAS_GOSPL_CPP_INTERFACE) && defined(USEMPI)

#include "gospl-remote.hpp"

#include <algorithm>
#include <cerrno>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <iostream>
#include <sstream>
#include <vector>

#include <sys/socket.h>
#include <sys/un.h>
#include <unistd.h>

#include "../utils.hpp"

// A message, either way, is three 64-bit integers, then a text and an array of doubles. The
// integers are the status (0: no error), the length of the text and that of the array.
// gospl_worker.py holds the other end.

namespace {

int channel = -1;

struct Reply {
    bool ok = false;
    std::vector<double> values;
};

// GoSPL's processes stop at an error, and DES cannot go on without them.
[[noreturn]] void lost_gospl()
{
    die(EXIT_RUNTIME_GOSPL, "GoSPL's processes stopped. The reason is in their log, gospl-worker.log.");
}

void send_all(const void* data, std::size_t size)
{
    const char* at = static_cast<const char*>(data);
    while (size) {
#ifdef MSG_NOSIGNAL
        const ssize_t sent = ::send(channel, at, size, MSG_NOSIGNAL);
#else
        const ssize_t sent = ::send(channel, at, size, 0);
#endif
        if (sent < 0 && errno == EINTR) continue;
        if (sent <= 0) lost_gospl();
        at += sent;
        size -= sent;
    }
}

void receive_all(void* data, std::size_t size)
{
    char* at = static_cast<char*>(data);
    while (size) {
        const ssize_t got = ::recv(channel, at, size, 0);
        if (got < 0 && errno == EINTR) continue;
        if (got <= 0) lost_gospl();
        at += got;
        size -= got;
    }
}

// Runs OPERATION with its arguments, lines of text and numbers, on GoSPL's ranks.
Reply call(const std::string& operation, const std::string& text = "", const std::vector<double>& values = {})
{
    if (channel < 0) return {};
    const std::string request = operation + '\n' + text;
    const std::int64_t header[3] = {0, std::int64_t(request.size()), std::int64_t(values.size())};
    send_all(header, sizeof(header));
    send_all(request.data(), request.size());
    send_all(values.data(), values.size() * sizeof(double));

    std::int64_t answer[3];
    receive_all(answer, sizeof(answer));
    std::string message(answer[1], '\0');
    Reply reply;
    reply.values.resize(answer[2]);
    receive_all(&message[0], message.size());
    receive_all(reply.values.data(), reply.values.size() * sizeof(double));
    reply.ok = answer[0] == 0;
    if (!reply.ok) std::cerr << "GoSPL: " << message << std::endl;
    return reply;
}

// The arguments of a call: the numbers of points and neighbours and the power, then the arrays.
std::vector<double> point_arguments(int num_points, int k, double power, const double* coords)
{
    std::vector<double> values = {double(num_points), double(k), power};
    values.insert(values.end(), coords, coords + 3*std::size_t(num_points));
    return values;
}

std::string state_arguments(const std::string& path, int state)
{
    std::ostringstream text;
    text << path << '\n' << state;
    return text.str();
}

}

int initialize_gospl_extensions()
{
    const char* path = std::getenv("DES_GOSPL_SOCKET");
    if (!path) {
        std::cerr << "In a build with usempi=1, GoSPL runs in processes of its own. "
                     "Start DES with gospl_driver/run_coupled.py." << std::endl;
        return -1;
    }
    sockaddr_un address{};
    address.sun_family = AF_UNIX;
    if (std::strlen(path) >= sizeof(address.sun_path)) {
        std::cerr << "The path of GoSPL's socket is too long: " << path << std::endl;
        return -1;
    }
    std::strcpy(address.sun_path, path);
    channel = ::socket(AF_UNIX, SOCK_STREAM, 0);
#ifdef SO_NOSIGPIPE   // macOS has no MSG_NOSIGNAL
    const int on = 1;
    if (channel >= 0) ::setsockopt(channel, SOL_SOCKET, SO_NOSIGPIPE, &on, sizeof(on));
#endif
    if (channel < 0 || ::connect(channel, reinterpret_cast<sockaddr*>(&address), sizeof(address)) != 0) {
        std::cerr << "Cannot reach GoSPL's processes at " << path << ": " << std::strerror(errno)
                  << ". DES's rank 0 must run on the host of run_coupled.py." << std::endl;
        finalize_gospl_extensions();
        return -1;
    }
    return 0;
}

// Closing the socket ends GoSPL's processes.
void finalize_gospl_extensions()
{
    if (channel >= 0) ::close(channel);
    channel = -1;
}

ModelHandle create_enhanced_model(const char* config_path)
{
    const Reply reply = call("create", config_path);
    return reply.ok ? int(reply.values.at(0)) : -1;
}

int destroy_model(ModelHandle)
{
    return call("destroy").ok ? 0 : -1;
}

double get_current_time(ModelHandle)
{
    const Reply reply = call("clock");
    return reply.ok ? reply.values.at(0) : -1.;
}

double get_time_step(ModelHandle)
{
    const Reply reply = call("clock");
    return reply.ok ? reply.values.at(1) : -1.;
}

int apply_elevation_data(ModelHandle, const double* coords, const double* elevations,
                         int num_points, int k, double power)
{
    std::vector<double> values = point_arguments(num_points, k, power, coords);
    values.insert(values.end(), elevations, elevations + num_points);
    return call("elevation", "", values).ok ? 0 : -1;
}

int set_surface_velocity(ModelHandle, const double* coords, const double* vx_yr,
                         const double* vy_yr, const double* vz_yr, int num_points, int k, double power)
{
    std::vector<double> values = point_arguments(num_points, k, power, coords);
    for (const double* component : {vx_yr, vy_yr, vz_yr})
        values.insert(values.end(), component, component + num_points);
    return call("velocity", "", values).ok ? 0 : -1;
}

int run_and_get_erosion(ModelHandle, double dt, const double* coords, int num_points,
                        double* erosion, int k, double power)
{
    std::vector<double> values = point_arguments(num_points, k, power, coords);
    values.push_back(dt);
    const Reply reply = call("erosion", "", values);
    if (!reply.ok || reply.values.size() != std::size_t(num_points)) return -1;
    std::copy(reply.values.begin(), reply.values.end(), erosion);
    return 0;
}

int run_remote_python(const std::string& source, bool every_rank)
{
    return call(every_rank ? "python" : "python on rank 0", source).ok ? 0 : -1;
}

int save_gospl_state(const std::string& path)
{
    const Reply reply = call("save", path);
    return reply.ok ? int(reply.values.at(0)) : 0;
}

bool load_gospl_mesh(const std::string& path, int state, const std::string& mesh_file)
{
    return call("load mesh", state_arguments(path, state) + '\n' + mesh_file).ok;
}

bool load_gospl_state(const std::string& path, int state)
{
    return call("load", state_arguments(path, state)).ok;
}

#endif
