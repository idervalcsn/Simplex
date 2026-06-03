#include "mpsReader.h"

#include <stdexcept>

mpsReader::mpsReader(string fileName)
{
    preprocess = 0;
    ifstream readFile(fileName);

    if (readFile.is_open())
    {
        // wall_clock timer;
        // timer.tic();

        // get rid of comments or blank line
        _findPos2Start(readFile);

        // get problem dimention
        _preprocScan(readFile);

        // extract data
        _extractData(readFile);

        // readFile.close();
        // time = timer.toc();

        // output
        //_printData();
    }
    else
    {
        cout << "Error: MPSREADER - File not found" << endl;
    }
    readFile.close();
}

mpsReader::mpsReader()
{
    preprocess = 0;
}

void mpsReader::read(string fileName, int pre)
{
    ifstream readFile(fileName);
    preprocess = pre;

    if (readFile.is_open())
    {
        // wall_clock timer;
        // timer.tic();

        // get rid of comments or blank line
        _findPos2Start(readFile);

        // get problem dimention
        _preprocScan(readFile);

        // extract data
        _extractData(readFile);

        // readFile.close();
        // time = timer.toc();

        // output
        //_printData();
    }
    else
    {
        cout << "Error: MPSREADER - File not found" << endl;
    }
    readFile.close();
}

void mpsReader::_findPos2Start(ifstream &readFile)
{
    long pos;
    string line;
    string firdWord;
    while (true)
    {
        pos = readFile.tellg();
        getline(readFile, line);
        if (line.empty())
            continue;
        else if (line.find("*") == 0)
            continue;
        else
        {
            readFile.seekg(pos, ios::beg); // go back one line
            break;
        }
    }
}

void mpsReader::_preprocScan(ifstream &readFile)
{
    n_rows = 0;
    n_rows_eq = 0;
    n_rows_inq = 0;
    n_cols = 0;

    bnd_exist = false;

    string tmp = "_";
    string tmpItem = "";

    string firstWord;
    readFile >> firstWord;

    while (!readFile.eof())
    {
        if (!firstWord.empty() && firstWord.find("*") != 0)
        {
            // ======= check termination ======
            if (_checkSectionName(firstWord) == 10)
                break;

            if (_checkSectionName(firstWord) == 8)
            {
                cout << "Error: MPSREASER - Currently cannot handle SOS" << endl;
                break;
            }

            if (_checkSectionName(firstWord) == 9)
            {
                cout << "Error: MPSREASER - Currently cannot handle RANGES" << endl;
                break;
            }
            if (_checkSectionName(firstWord) == 7)
            {
                cout << "Error: MPSREASER - Currently cannot handle OBJSENSE" << endl;
                break;
            }

            if (_checkSectionName(firstWord) == 6)
            {
                cout << "Error: MPSREASER - Currently cannot handle QUADOBJ" << endl;
                break;
            }
            // ======= end check termination ======

            // ======= preprocess sections ======
            if (_checkSectionName(firstWord) == 1) // name
            {
                readFile >> Name;
                _nextLine(readFile);
                readFile >> firstWord;
            }
            else if (_checkSectionName(firstWord) == 2) // rows
            {
                // update firstWord and row_list
                readFile >> firstWord;

                while (_checkSectionName(firstWord) == -1)
                {

                    // count n_rows, n_rows_eq, n_rows_inq
                    /*if (firstWord.compare("E") == 0)
                    {
                        n_rows++;
                        n_rows_eq++;
                    }*/
                    if (firstWord.compare("L") == 0 || firstWord.compare("G") == 0 || firstWord.compare("E") == 0)
                    {
                        n_rows++;
                        n_rows_inq++;
                    }
                    else if (firstWord.compare("N") == 0)
                    {
                        n_rows++;
                    }
                    // store row labels
                    row_labels.push_back(firstWord);

                    // get row_list
                    readFile >> tmpItem;
                    row_list.push_back(tmpItem);

                    _nextLine(readFile);
                    readFile >> firstWord;
                }
            }
            else if (_checkSectionName(firstWord) == 3) // cols
            {
                // get postion
                col_pos = readFile.tellg();

                readFile >> firstWord;

                while (_checkSectionName(firstWord) == -1) // continue if the keyword is not a feild name
                {
                    if (firstWord.compare(tmp) != 0)
                    {
                        // update column list
                        col_list.push_back(firstWord);

                        // count columns
                        n_cols++;
                        tmp = firstWord;
                    }
                    _nextLine(readFile);
                    readFile >> firstWord;
                }
            }
            else if (_checkSectionName(firstWord) == 4) // rhs
            {
                rhs_pos = readFile.tellg();
                _nextLine(readFile);
                readFile >> firstWord;
            }
            else if (_checkSectionName(firstWord) == 5) // bounds
            {
                bnd_exist = true;

                bnd_pos = readFile.tellg();
                _nextLine(readFile);
                readFile >> firstWord;
            }
            else // not a keywod of sections
            {
                _nextLine(readFile);
                readFile >> firstWord;
            }
            // ======= end preprocess sections termination ======
        }
    }
}

void mpsReader::_extractData(ifstream &readFile)
{
    MatrixXd Araw = MatrixXd::Zero(n_rows, n_cols);
    VectorXd braw = VectorXd::Zero(n_rows);

    // get Araw
    _getAraw(readFile, Araw);
    // cout << Araw << endl;

    // get rhs
    _getbraw(readFile, braw);
    // braw.print("braw: ");

    // get c
    c = VectorXd::Zero(n_cols + n_rows_inq);
    _splitC(Araw, c);

    // cout << "braw: " << braw << endl;

    // get bounds

    lb = VectorXd::Zero(n_cols + n_rows_inq);
    ub = VectorXd::Zero(n_cols + n_rows_inq);
    ub.fill(numeric_limits<double>::infinity());

    if (bnd_exist)
        _getBnds(readFile);

    // split Araw to A, Aeq, c
    // and splict braw to b and beq
    A = MatrixXd::Zero(n_rows_inq + n_rows_eq, n_cols + n_rows_inq);
    b = VectorXd::Zero(n_rows_inq + n_rows_eq);
    _splitRaw(Araw, braw, c, A, b);
}

void mpsReader::_getAraw(ifstream &readFile, MatrixXd &Araw)
{
    string line, colName, rowName;
    double value;
    int colIdx = 0, rowIdx = 0;

    // go to the the postion of cols
    readFile.seekg(col_pos, ios::beg);
    _nextLine(readFile);
    do
    {
        // clear
        colName = "";
        rowName = "";
        value = 0.0;

        // read one line
        getline(readFile, line);
        istringstream thisLine(line);

        // cout << thisLine.str() << endl;

        thisLine >> colName;

        // break if get to next section
        if (_checkSectionName(colName) != -1)
            break;

        // get col index
        colIdx = _getIndex(col_list, colName);

        while (thisLine >> rowName >> value)
        {
            // get row index
            rowIdx = _getIndex(row_list, rowName);

            Araw(rowIdx, colIdx) = value;
        }

    } while (true);
}

void mpsReader::_getbraw(std::ifstream &readFile, VectorXd &braw)
{
    std::string line, colName, rowName;
    double value;
    int rowIdx = 0;
    // go to the position of rhs
    readFile.seekg(rhs_pos, std::ios::beg);
    _nextLine(readFile);

    do
    {
        // read one line
        getline(readFile, line);
        std::istringstream thisLine(line);

        thisLine >> colName;

        // cout << thisLine.str() << endl;

        if (_checkSectionName(colName) != -1)
            break;

        while (thisLine >> rowName >> value)
        {
            // get row index
            rowIdx = _getIndex(row_list, rowName);

            braw(rowIdx) = value;
        }

    } while (true);
}

void mpsReader::_getBnds(std::ifstream &readFile)
{
    std::string label, colName, rowName;

    double value;

    int colIdx = 0;

    readFile.seekg(bnd_pos, std::ios::beg);
    _nextLine(readFile);

    do
    {
        string line;
        getline(readFile, line);
        istringstream iss(line);
        iss >> label >> rowName >> colName >> value;
        colIdx = _getIndex(col_list, colName);
        // cout << "l: " << label << " " << colName << endl;
        if (label == "LO")
            lb(colIdx) = value;
        else if (label == "UP")
            ub(colIdx) = value;
        else if (label == "FR")
        {
            ub(colIdx) = numeric_limits<double>::infinity();
            lb(colIdx) = -numeric_limits<double>::infinity();
        }
        else if (label == "FX")
        {
            ub(colIdx) = value;
            lb(colIdx) = value;
        }
        {
            if (_checkSectionName(label) == 10)
            {
                std::cout << /*"Error: MPSREADER only accept LO and UP for Bounds"*/ std::endl;
                break;
            }
        }

    } while (true);
}

void mpsReader::_splitC(MatrixXd &Araw, VectorXd &c)
{
    for (int i = n_rows - 1; i >= 0; i--)
    {
        if (row_labels[i] == "N"){
            c.head(n_cols) = Araw.row(i).transpose();
            row_labels[i] = "X";
            Araw.row(i).setZero();
        }

    }
}

void mpsReader::_splitRaw(MatrixXd &Araw, VectorXd &braw, VectorXd &c, MatrixXd &A, VectorXd &b)
{
    int counter = 0, counter_inq = 0;

    for (int i = 0; i < n_rows; i++)
    {
        if (row_labels[i] != "X"){
            A.block(counter, 0, 1, n_cols) = Araw.row(i);
            //b.row(counter) = braw.row(i);
            if (row_labels[i] == "L"){
                A(counter, n_cols + counter_inq) = -1;
                lb(n_cols + counter_inq) = -numeric_limits<double>::infinity();
                ub(n_cols + counter_inq) = braw(i);
                // cout << "braw(i): " << braw(i) << " " << n_cols + counter_inq << endl;
                counter_inq++;
            }
            else if (row_labels[i] == "G"){
                A(counter, n_cols + counter_inq) = -1;
                ub(n_cols + counter_inq) = numeric_limits<double>::infinity();
                lb(n_cols + counter_inq) = braw(i);
                // cout << "braw(i): " << braw(i) << endl;
                counter_inq++;
            }
            else if (row_labels[i] == "E"){
                A(counter, n_cols + counter_inq) = -1;
                ub(n_cols + counter_inq) = braw(i);
                lb(n_cols + counter_inq) = braw(i);
                // cout << "braw(i): " << braw(i) << endl;
                counter_inq++;
            }
            counter++;
        }
    }
}

int mpsReader::_checkSectionName(string checkWord) const
{

    if (checkWord.compare("NAME") == 0)
        return 1;
    else if (checkWord.compare("ROWS") == 0)
        return 2;
    else if (checkWord.compare("COLUMNS") == 0)
        return 3;
    else if (checkWord.compare("RHS") == 0)
        return 4;
    else if (checkWord.compare("BOUNDS") == 0)
        return 5;
    else if (checkWord.compare("QUADOBJ") == 0)
        return 6;
    else if (checkWord.compare("OBJSENSE") == 0)
        return 7;
    else if (checkWord.compare("SOS") == 0)
        return 8;
    else if (checkWord.compare("RANGES") == 0)
        return 9;
    else if (checkWord.compare("ENDATA") == 0)
        return 10;
    else if (checkWord.compare("FR") == 0)
        return 11;
    else
        return -1;
}

void mpsReader::_nextLine(ifstream &readFile)
{
    readFile.ignore(numeric_limits<streamsize>::max(), '\n');
}
int mpsReader::_getIndex(vector<string> &list, string item) const
{
    int idx = (int)(find(list.begin(), list.end(), item) - list.begin());

    if (idx >= (int)list.size())
        idx = -1;

    return idx;
}

MpsProblem readMps(const string &filename)
{
    const double INF = numeric_limits<double>::infinity();

    mpsReader yr(filename);

    if (yr.n_rows == 0 || yr.n_cols == 0)
        throw runtime_error("falha ao ler MPS: " + filename);

    int n_orig = yr.n_cols;
    int m = yr.A.rows();  

    MatrixXd A_raw  = yr.A.leftCols(n_orig);
    VectorXd c_orig = yr.c.head(n_orig);

    VectorXd b_raw(m);
    vector<char> row_type(m);
    for (int i = 0; i < m; i++)
    {
        double slb = yr.lb(n_orig + i);
        double sub = yr.ub(n_orig + i);
        if (slb == -INF)        { row_type[i] = 'L'; b_raw(i) = sub; }
        else if (sub == INF)    { row_type[i] = 'G'; b_raw(i) = slb; }
        else                    { row_type[i] = 'E'; b_raw(i) = slb; }
    }

    vector<double> lb(n_orig), ub(n_orig);
    for (int j = 0; j < n_orig; j++) { lb[j] = yr.lb(j); ub[j] = yr.ub(j); }


    double obj_shift = 0.0;

    vector<bool> is_fx(n_orig, false);
    for (int j = 0; j < n_orig; j++)
    {
        if (lb[j] == ub[j] && lb[j] != -INF && lb[j] != INF)
        {
            is_fx[j] = true;
            double v = lb[j];
            obj_shift += c_orig(j) * v;
            for (int i = 0; i < m; i++) b_raw(i) -= A_raw(i, j) * v;
        }
    }

    for (int j = 0; j < n_orig; j++)
    {
        if (is_fx[j]) continue;
        if (lb[j] > 0 && lb[j] != INF)
        {
            obj_shift += c_orig(j) * lb[j];
            for (int i = 0; i < m; i++) b_raw(i) -= A_raw(i, j) * lb[j];
            if (ub[j] != INF) ub[j] -= lb[j];
            lb[j] = 0;
        }
    }

    vector<int> active_cols;
    for (int j = 0; j < n_orig; j++)
        if (!is_fx[j]) active_cols.push_back(j);
    int n_active = (int)active_cols.size();

    vector<int> split_partner(n_orig, -1);
    int n_splits = 0;
    for (int j : active_cols) if (lb[j] == -INF) n_splits++;

    int splits_offset = n_active;
    int splits_filled = 0;
    for (int j : active_cols)
    {
        if (lb[j] == -INF)
        {
            split_partner[j] = splits_offset + splits_filled;
            splits_filled++;
        }
    }

    int n_slacks = 0;
    for (int i = 0; i < m; i++)
        if (row_type[i] == 'L' || row_type[i] == 'G') n_slacks++;
    int n_ub = 0;
    for (int j : active_cols)
        if (ub[j] != INF) n_ub++;

    int m_final = m + n_ub;
    int n_final = n_active + n_splits + n_slacks + n_ub;

    MatrixXd A = MatrixXd::Zero(m_final, n_final);
    VectorXd b = VectorXd::Zero(m_final);
    VectorXd c = VectorXd::Zero(n_final);

    for (int jnew = 0; jnew < n_active; jnew++)
    {
        int j = active_cols[jnew];
        c(jnew) = c_orig(j);
        if (split_partner[j] >= 0) c(split_partner[j]) = -c_orig(j);
    }

    int slack_offset = n_active + n_splits;
    int slack_cursor = 0;
    for (int i = 0; i < m; i++)
    {
        for (int jnew = 0; jnew < n_active; jnew++)
        {
            int j = active_cols[jnew];
            double v = A_raw(i, j);
            A(i, jnew) = v;
            if (split_partner[j] >= 0) A(i, split_partner[j]) = -v;
        }
        b(i) = b_raw(i);

        if (row_type[i] == 'L')      { A(i, slack_offset + slack_cursor) =  1.0; slack_cursor++; }
        else if (row_type[i] == 'G') { A(i, slack_offset + slack_cursor) = -1.0; slack_cursor++; }
    }

    int ub_slack_offset = n_active + n_splits + n_slacks;
    int ub_cursor = 0;
    for (int jnew = 0; jnew < n_active; jnew++)
    {
        int j = active_cols[jnew];
        if (ub[j] == INF) continue;
        int row = m + ub_cursor;
        A(row, jnew) = 1.0;
        if (split_partner[j] >= 0) A(row, split_partner[j]) = -1.0;
        A(row, ub_slack_offset + ub_cursor) = 1.0;
        b(row) = ub[j];
        ub_cursor++;
    }

    MpsProblem p;
    p.name = yr.Name;
    p.A = std::move(A);
    p.b = std::move(b);
    p.c = std::move(c);
    p.obj_shift = obj_shift;
    p.n_original_vars = n_active;
    return p;
}
