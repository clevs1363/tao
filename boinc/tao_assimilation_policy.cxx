/*
 * Copyright 2012, 2009 Travis Desell and the University of North Dakota.
 *
 * This file is part of the Toolkit for Asynchronous Optimization (TAO).
 *
 * TAO is free software: you can redistribute it and/or modify
 * it under the terms of the GNU General Public License as published by
 * the Free Software Foundation, either version 3 of the License, or
 * (at your option) any later version.
 *
 * TAO is distributed in the hope that it will be useful,
 * but WITHOUT ANY WARRANTY; without even the implied warranty of
 * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
 * GNU General Public License for more details.
 *
 * You should have received a copy of the GNU General Public License
 * along with TAO.  If not, see <http://www.gnu.org/licenses/>.
 * */

#include "config.h"
#include <vector>
#include <string>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <sys/stat.h>
#include <unistd.h>

#include "boinc_db.h"
#include "error_numbers.h"
#include "filesys.h"
#include "sched_config.h"
#include "validate_util.h"

using namespace std;

static const char* HISTOGRAM_NAME = "simulation_histogram.txt";

// Publish a complete file by rename; retries replace the same ID-based path.
static int archive_file(const string& source, const string& destination) {
    struct stat info;
    if (stat(source.c_str(), &info) || !S_ISREG(info.st_mode)
        || info.st_size <= 0 || info.st_size > 10485760) {
        return ERR_FOPEN;
    }
    string pattern = destination + ".tmp.XXXXXX";
    vector<char> temporary(pattern.begin(), pattern.end());
    temporary.push_back(0);
    int fd = mkstemp(&temporary[0]);
    if (fd < 0) return ERR_FOPEN;
    close(fd);
    int rc = boinc_copy(source.c_str(), &temporary[0]);
    if (!rc) {
        FILE* file = fopen(&temporary[0], "rb");
        if (!file) rc = ERR_FOPEN;
        else {
            if (fsync(fileno(file))) rc = ERR_FOPEN;
            if (fclose(file)) rc = ERR_FOPEN;
        }
    }
    if (!rc && rename(&temporary[0], destination.c_str())) rc = ERR_FOPEN;
    if (rc) remove(&temporary[0]);
    return rc;
}


// Keep workunit parameters and returned fitness after BOINC database cleanup.
static int archive_text(const string& text, const string& destination) {
    string pattern = destination + ".tmp.XXXXXX";
    vector<char> temporary(pattern.begin(), pattern.end());
    temporary.push_back(0);
    int fd = mkstemp(&temporary[0]);
    if (fd < 0) return ERR_FOPEN;
    FILE* file = fdopen(fd, "wb");
    if (!file) {
        close(fd);
        remove(&temporary[0]);
        return ERR_FOPEN;
    }
    int rc = 0;
    if (fwrite(text.data(), 1, text.size(), file) != text.size()) rc = ERR_FOPEN;
    if (fflush(file) || fsync(fileno(file))) rc = ERR_FOPEN;
    if (fclose(file)) rc = ERR_FOPEN;
    if (!rc && rename(&temporary[0], destination.c_str())) rc = ERR_FOPEN;
    if (rc) remove(&temporary[0]);
    return rc;
}

void assimilate_handler_usage() {
}

int assimilate_handler_init(int, char**) {
    return 0;
}

int assimilate_handler(WORKUNIT& wu, vector<RESULT>&, RESULT& canonical_result) {
    // Existing fitness insertion remains in the validator.
    if (!wu.canonical_resultid) return 0;

    vector<OUTPUT_FILE_INFO> files;
    int rc = get_output_file_infos(canonical_result, files);
    if (rc) return rc;
    string source;
    string initial_source;
    for (size_t i = 0; i < files.size(); ++i) {
        string logical;
        rc = get_logical_name(canonical_result, files[i].path, logical);
        if (rc) return rc;
        if (logical == HISTOGRAM_NAME) {
            if (!source.empty()) return ERR_XML_PARSE;
            source = files[i].path;
        } else if (logical == string(HISTOGRAM_NAME) + ".initial") {
            if (!initial_source.empty()) return ERR_XML_PARSE;
            initial_source = files[i].path;
        }
    }
    // Legacy searches and other applications have no histogram output.
    if (source.empty()) return initial_source.empty() ? 0 : ERR_XML_PARSE;

    string root = config.project_path("histogram_archive");
    rc = boinc_mkdir(root.c_str());
    if (rc) return rc;
    char ids[96];
    snprintf(ids, sizeof(ids), "/wu_%lld_result_%lld.hist",
        (long long)wu.id, (long long)canonical_result.id);
    string destination = root + ids;
    rc = archive_text(wu.xml_doc, destination + ".workunit.xml");
    if (!rc) rc = archive_text(canonical_result.stderr_out, destination + ".stderr.txt");
    if (!rc) rc = archive_file(source, destination);
    // Old templates omit this reference; new templates require its file.
    if (!rc && !initial_source.empty()) {
        rc = archive_file(initial_source, destination + ".initial");
    }
    if (rc) {
        fprintf(stderr, "Histogram archive failed for workunit %lld, result %lld: %d\n",
            (long long)wu.id, (long long)canonical_result.id, rc);
    }
    // A nonzero return prevents BOINC from marking assimilation complete.
    return rc;
}
