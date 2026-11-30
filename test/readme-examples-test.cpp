#include <catch.hpp>
#include <iostream>
#include <cstdlib>
#include <filesystem>
#include <string>
#include <sstream>
#include <fstream>

#include "utils.hpp"

namespace fs = std::filesystem;
TEST_CASE("Shell Script readme-examples-test cppified") 
{
    /* create temporary directory */
    fs::path tmpPath = fs::temp_directory_path();
    std::error_code ec;
    CHECK(!ec); //make sure no error in creating temp directory

    CHECK(RunTestCMD("./lost pipeline "
    "--generate 1 "
    "--plot-raw-input " + fs::absolute(tmpPath).string() + "/raw-input.png "
    "--plot-input " + fs::absolute(tmpPath).string() + "/input.png") == "0");

    CHECK(RunTestCMD("./lost pipeline "
    "--generate 1 "
    "--generate-x-resolution 1024 "
    "--generate-y-resolution 1024 "
    "--fov 30 "
    "--generate-zero-mag-photons 20000 "
    "--generate-spread-stddev 1 "
    "--generate-read-noise-stddev 0.05 "
    "--generate-ra 88 "
    "--generate-de 7 "
    "--generate-roll 0 "
    "--plot-raw-input " + fs::absolute(tmpPath).string() + "/raw-input.png " 
    "--plot-input " + fs::absolute(tmpPath).string() + "/annotated-input.png") == "0");

    CHECK(RunTestCMD("./lost database "
    "--max-stars 5000 "
    "--kvector "
    "--kvector-min-distance 0.2 "
    "--kvector-max-distance 15 "
    "--kvector-distance-bins 10000 "
    "--output " + fs::absolute(tmpPath).string() + "/my-database.dat") == "0");
    
    CHECK(RunTestCMD("./lost pipeline "
    "--png test/test_img_7660.png "
    "--focal-length 49 "
    "--pixel-size 22.2 "
    "--centroid-algo cog "
    "--centroid-mag-filter 5 "
    "--database " + fs::absolute(tmpPath).string() + "/my-database.dat " 
    "--star-id-algo py "
    "--angular-tolerance 0.05 "
    "--false-stars 1000 "
    "--max-mismatch-prob 0.0001 "
    "--attitude-algo dqm "
    "--plot-output " + fs::absolute(tmpPath).string() + "/annotated-7660.png "
    "--print-attitude " + fs::absolute(tmpPath).string() + "/attitude.txt") == "0");
    
    //open attitude.txt and copy contents into attStr
    std::ifstream att(tmpPath / "attitude.txt");
    CHECK(att.is_open() == 1);

    std::ostringstream attBuf;
    attBuf << att.rdbuf();
    std::string attStr = attBuf.str();

    //parse attitude readings
    int ra = ParseIntAfter(attStr, "attitude_ra ", 12);
    CHECK(ra == 17);

    int de = ParseIntAfter(attStr, "attitude_de ", 12);
    CHECK(de == 63);

    int roll = ParseIntAfter(attStr, "attitude_roll ", 14);
    CHECK(roll == 12);
}

