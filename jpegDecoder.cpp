#include <iostream>
#include "grid.h"
#include "gcanvas.h"
#include "huffman.h"
using namespace std;

//ADDED from standard C++ library
#include <fstream>
#include <cmath>
#include <algorithm>
#include <string>

// ==================== STRUCTURES ====================

struct JPEGComponent {
    int id;
    int hSample, vSample;
    int quantTableId;
    int huffmanDCId;
    int huffmanACId;
};

struct JPEGInfo {
    int width;
    int height;
    int numComponents;
    Vector<JPEGComponent> components;
    Map<int, Grid<int>> quantTables;
    Map<int, EncodingTreeNode*> huffmanDCTrees;
    Map<int, EncodingTreeNode*> huffmanACTrees;
};

// ==================== HELPER FUNCTIONS ====================

int readByte(ifstream& input) {
    unsigned char byte;
    input.read(reinterpret_cast<char*>(&byte), 1);
    return byte;
}

int read2Bytes(ifstream& input) {
    int byte1 = readByte(input);
    int byte2 = readByte(input);
    return (byte1 << 8) | byte2;
}

// Zigzag order for 8x8 blocks
const int ZIGZAG[64] = {
    0,  1,  5,  6,  14, 15, 27, 28,
    2,  4,  7,  13, 16, 26, 29, 42,
    3,  8,  12, 17, 25, 30, 41, 43,
    9,  11, 18, 24, 31, 40, 44, 53,
    10, 19, 23, 32, 39, 45, 52, 54,
    20, 22, 33, 38, 46, 51, 55, 60,
    21, 34, 37, 47, 50, 56, 59, 61,
    35, 36, 48, 49, 57, 58, 62, 63
};

// Build Huffman tree from JPEG table specification
EncodingTreeNode* buildHuffmanTreeFromJPEGTable(const Vector<int>& codeLengths,
                                                const Vector<int>& values) {
    Queue<Bit> treeShape;
    Queue<char> treeLeaves;

    // Generate Huffman codes according to JPEG spec
    Vector<int> codes;
    int code = 0;
    int symbolIndex = 0;

    for (int bitLength = 1; bitLength <= 16; bitLength++) {
        int numCodes = codeLengths[bitLength - 1];

        for (int i = 0; i < numCodes; i++) {
            // Store code and corresponding symbol
            codes.add(code);
            code++;
            symbolIndex++;
        }
        code <<= 1;
    }

    // Now build the tree structure using the codes
    // We'll create a manual tree structure and then flatten it
    EncodingTreeNode* root = new EncodingTreeNode(nullptr, nullptr);

    symbolIndex = 0;
    for (int bitLength = 1; bitLength <= 16; bitLength++) {
        int numCodes = codeLengths[bitLength - 1];

        for (int i = 0; i < numCodes; i++) {
            int code = codes[symbolIndex];
            int symbol = values[symbolIndex];
            symbolIndex++;

            // Navigate/create path in tree
            EncodingTreeNode* current = root;
            for (int bit = bitLength - 1; bit >= 0; bit--) {
                bool goRight = (code >> bit) & 1;

                if (bit == 0) {
                    // Leaf node
                    if (goRight) {
                        current->one = new EncodingTreeNode(static_cast<char>(symbol));
                    } else {
                        current->zero = new EncodingTreeNode(static_cast<char>(symbol));
                    }
                } else {
                    // Internal node
                    if (goRight) {
                        if (!current->one) {
                            current->one = new EncodingTreeNode(nullptr, nullptr);
                        }
                        current = current->one;
                    } else {
                        if (!current->zero) {
                            current->zero = new EncodingTreeNode(nullptr, nullptr);
                        }
                        current = current->zero;
                    }
                }
            }
        }
    }

    return root;
}

// Decode one Huffman symbol using decodeText from huffman.cpp
int decodeHuffmanSymbol(EncodingTreeNode* tree, Queue<Bit>& bits) {
    // Collect bits for exactly one symbol by walking the tree
    Queue<Bit> symbolBits;
    EncodingTreeNode* current = tree;

    // Walk tree until we hit a leaf
    while (!current->isLeaf() && !bits.isEmpty()) {
        Bit bit = bits.dequeue();
        symbolBits.enqueue(bit);

        if (bit == 0) {
            current = current->zero;
        } else {
            current = current->one;
        }
    }

    if (!current->isLeaf()) {
        return -1; // Error - ran out of bits
    }

    // Now use decodeText from huffman.cpp to decode this one symbol
    string decoded = decodeText(tree, symbolBits);

    if (decoded.length() != 1) {
        return -1; // Error
    }

    return static_cast<unsigned char>(decoded[0]);
}

// Read additional bits to decode magnitude
int receiveExtend(int code, Queue<Bit>& bits) {
    if (code == 0) return 0;

    int value = 0;
    for (int i = 0; i < code; i++) {
        if (bits.isEmpty()) return 0;
        Bit bit = bits.dequeue();
        value = (value << 1) | (bit == 1 ? 1 : 0);
    }

    // If high bit is 0, value is negative
    if (value < (1 << (code - 1))) {
        value -= (1 << code) - 1;
    }

    return value;
}

// Decode one 8x8 block of DCT coefficients
Vector<int> decodeBlock(EncodingTreeNode* dcTree, EncodingTreeNode* acTree,
                        Queue<Bit>& bits, int& prevDC) {
    Vector<int> block(64, 0);

    // Decode DC coefficient
    int dcSymbol = decodeHuffmanSymbol(dcTree, bits);
    if (dcSymbol < 0) return block;

    int dcDiff = receiveExtend(dcSymbol, bits);
    prevDC += dcDiff;
    block[0] = prevDC;

    // Decode AC coefficients
    int position = 1;
    while (position < 64) {
        int acSymbol = decodeHuffmanSymbol(acTree, bits);
        if (acSymbol < 0) break;

        if (acSymbol == 0x00) {
            // EOB - rest of block is zero
            break;
        }

        int runLength = (acSymbol >> 4) & 0x0F;
        int size = acSymbol & 0x0F;

        position += runLength;

        if (position >= 64) break;

        int acValue = receiveExtend(size, bits);
        block[position] = acValue;
        position++;
    }

    return block;
}

// Dequantize block
Grid<double> dequantize(const Vector<int>& block, const Grid<int>& quantTable) {
    Grid<double> result(8, 8);

    for (int i = 0; i < 64; i++) {
        int row = ZIGZAG[i] / 8;
        int col = ZIGZAG[i] % 8;
        result[row][col] = block[i] * quantTable[row][col];
    }

    return result;
}

// Inverse DCT
Grid<double> inverseDCT(const Grid<double>& coeffs) {
    Grid<double> spatial(8, 8);
    const double PI = 3.14159265358979323846;

    for (int y = 0; y < 8; y++) {
        for (int x = 0; x < 8; x++) {
            double sum = 0.0;

            for (int v = 0; v < 8; v++) {
                for (int u = 0; u < 8; u++) {
                    double cu = (u == 0) ? 1.0/sqrt(2.0) : 1.0;
                    double cv = (v == 0) ? 1.0/sqrt(2.0) : 1.0;

                    sum += cu * cv * coeffs[v][u] *
                           cos((2*x + 1) * u * PI / 16.0) *
                           cos((2*y + 1) * v * PI / 16.0);
                }
            }

            spatial[y][x] = sum / 4.0;
        }
    }

    return spatial;
}

int clamp(double value) {
    if (value < 0) return 0;
    if (value > 255) return 255;
    return static_cast<int>(value + 0.5);
}

void ycbcrToRGB(double y, double cb, double cr, int& r, int& g, int& b) {
    r = clamp(y + 1.402 * cr + 128);
    g = clamp(y - 0.34414 * cb - 0.71414 * cr + 128);
    b = clamp(y + 1.772 * cb + 128);
}

// ==================== MAIN DECODER ====================

void loadJpeg(GCanvas& img, string filename) {
    ifstream input(filename, ios::binary);
    if (!input) {
        cerr << "Cannot open file: " << filename << endl;
        return;
    }

    //PRINT
    cout << "File opened successfully: " << filename << endl;

    JPEGInfo jpegInfo;
    Queue<Bit> compressedBits;

    // Read JPEG markers
    while (true) {
        int marker1 = readByte(input);
        if (marker1 != 0xFF) continue;

        int marker2 = readByte(input);

        // SOI - Start of Image
        if (marker2 == 0xD8) {
            continue;
        }

        // SOF0 - Start of Frame (Baseline DCT)
        if (marker2 == 0xC0) {
            int length = read2Bytes(input);
            int precision = readByte(input);
            jpegInfo.height = read2Bytes(input);
            jpegInfo.width = read2Bytes(input);
            jpegInfo.numComponents = readByte(input);

            for (int i = 0; i < jpegInfo.numComponents; i++) {
                JPEGComponent comp;
                comp.id = readByte(input);
                int sampling = readByte(input);
                comp.hSample = (sampling >> 4) & 0x0F;
                comp.vSample = sampling & 0x0F;
                comp.quantTableId = readByte(input);
                jpegInfo.components.add(comp);
            }
            continue;
        }

        // DQT - Define Quantization Table
        if (marker2 == 0xDB) {
            int length = read2Bytes(input);
            int bytesRead = 2;

            while (bytesRead < length) {
                int tableInfo = readByte(input);
                bytesRead++;

                int precision = (tableInfo >> 4) & 0x0F;
                int tableId = tableInfo & 0x0F;

                Grid<int> table(8, 8);

                for (int i = 0; i < 64; i++) {
                    int value;
                    if (precision == 0) {
                        value = readByte(input);
                        bytesRead++;
                    } else {
                        value = read2Bytes(input);
                        bytesRead += 2;
                    }

                    int row = ZIGZAG[i] / 8;
                    int col = ZIGZAG[i] % 8;
                    table[row][col] = value;
                }

                jpegInfo.quantTables[tableId] = table;
            }
            continue;
        }

        // DHT - Define Huffman Table
        if (marker2 == 0xC4) {
            int length = read2Bytes(input);
            int bytesRead = 2;

            while (bytesRead < length) {
                int tableInfo = readByte(input);
                bytesRead++;

                int tableClass = (tableInfo >> 4) & 0x0F;  // 0=DC, 1=AC
                int tableId = tableInfo & 0x0F;

                Vector<int> codeLengths;
                int totalSymbols = 0;

                for (int i = 0; i < 16; i++) {
                    int count = readByte(input);
                    bytesRead++;
                    codeLengths.add(count);
                    totalSymbols += count;
                }

                Vector<int> values;
                for (int i = 0; i < totalSymbols; i++) {
                    values.add(readByte(input));
                    bytesRead++;
                }

                EncodingTreeNode* tree = buildHuffmanTreeFromJPEGTable(codeLengths, values);

                if (tableClass == 0) {
                    jpegInfo.huffmanDCTrees[tableId] = tree;
                } else {
                    jpegInfo.huffmanACTrees[tableId] = tree;
                }
            }
            continue;
        }

        // SOS - Start of Scan
        if (marker2 == 0xDA) {
            int length = read2Bytes(input);
            int numComponents = readByte(input);

            for (int i = 0; i < numComponents; i++) {
                int compId = readByte(input);
                int huffmanTables = readByte(input);

                // Find component and set Huffman table IDs
                for (int j = 0; j < jpegInfo.components.size(); j++) {
                    if (jpegInfo.components[j].id == compId) {
                        jpegInfo.components[j].huffmanDCId = (huffmanTables >> 4) & 0x0F;
                        jpegInfo.components[j].huffmanACId = huffmanTables & 0x0F;
                    }
                }
            }

            // Skip spectral selection and successive approximation
            readByte(input);  // Ss
            readByte(input);  // Se
            readByte(input);  // Ah/Al

            // Read compressed data (entropy-coded segment)
            int prevByte = -1;
            while (true) {
                int byte = readByte(input);
                if (input.eof()) break;

                if (prevByte == 0xFF) {
                    if (byte == 0x00) {
                        // Stuffed byte - 0xFF is data
                        for (int bit = 7; bit >= 0; bit--) {
                            compressedBits.enqueue(Bit((prevByte >> bit) & 1));
                        }
                        prevByte = -1;
                        continue;
                    } else if (byte >= 0xD0 && byte <= 0xD7) {
                        // RST marker - skip
                        prevByte = -1;
                        continue;
                    } else {
                        // End marker or other marker
                        break;
                    }
                } else if (byte == 0xFF) {
                    // Store previous byte if valid
                    if (prevByte != -1) {
                        for (int bit = 7; bit >= 0; bit--) {
                            compressedBits.enqueue(Bit((prevByte >> bit) & 1));
                        }
                    }
                    prevByte = 0xFF;
                    continue;
                } else {
                    // Regular data byte
                    if (prevByte != -1 && prevByte != 0xFF) {
                        for (int bit = 7; bit >= 0; bit--) {
                            compressedBits.enqueue(Bit((prevByte >> bit) & 1));
                        }
                    }
                    prevByte = byte;
                }
            }

            // Add last byte if not a marker
            if (prevByte != -1 && prevByte != 0xFF) {
                for (int bit = 7; bit >= 0; bit--) {
                    compressedBits.enqueue(Bit((prevByte >> bit) & 1));
                }
            }

            break;  // End of SOS processing
        }

        // EOI - End of Image
        if (marker2 == 0xD9) {
            break;
        }

        // Skip unknown markers
        if (marker2 >= 0xE0 && marker2 <= 0xEF) {
            int length = read2Bytes(input);
            for (int i = 2; i < length; i++) {
                readByte(input);
            }
            continue;
        }

        // Skip other markers
        if (marker2 != 0x00) {
            int length = read2Bytes(input);
            for (int i = 2; i < length; i++) {
                readByte(input);
            }
        }
    }

    input.close();

    //PRINT
    cout << "Parsing complete!" << endl;  // ADD HERE (after input.close())
    cout << "Width: " << jpegInfo.width << ", Height: " << jpegInfo.height << endl;  // ADD HERE
    cout << "Components: " << jpegInfo.numComponents << endl;  // ADD HERE
    cout << "Compressed bits: " << compressedBits.size() << endl;  // ADD HERE

    // ==================== DECODE IMAGE DATA ====================

    // Calculate MCU dimensions
    int maxHSample = 1, maxVSample = 1;
    for (const JPEGComponent& comp : jpegInfo.components) {
        maxHSample = max(maxHSample, comp.hSample);
        maxVSample = max(maxVSample, comp.vSample);
    }

    int mcuWidth = 8 * maxHSample;
    int mcuHeight = 8 * maxVSample;
    int mcuCols = (jpegInfo.width + mcuWidth - 1) / mcuWidth;
    int mcuRows = (jpegInfo.height + mcuHeight - 1) / mcuHeight;
    int mcusPerRow = (jpegInfo.width + mcuWidth - 1) / mcuWidth;

    Vector<Vector<Grid<double>>> componentBlocks(jpegInfo.numComponents);

    // Decode all MCUs
    Vector<int> prevDC(jpegInfo.numComponents, 0);

    for (int mcuY = 0; mcuY < mcuRows; mcuY++) {
        for (int mcuX = 0; mcuX < mcuCols; mcuX++) {
            for (int compIdx = 0; compIdx < jpegInfo.numComponents; compIdx++) {
                JPEGComponent& comp = jpegInfo.components[compIdx];
                EncodingTreeNode* dcTree = jpegInfo.huffmanDCTrees[comp.huffmanDCId];
                EncodingTreeNode* acTree = jpegInfo.huffmanACTrees[comp.huffmanACId];
                Grid<int>& quantTable = jpegInfo.quantTables[comp.quantTableId];

                for (int v = 0; v < comp.vSample; v++) {
                    for (int h = 0; h < comp.hSample; h++) {
                        if (compressedBits.isEmpty()) break;

                        Vector<int> coeffs = decodeBlock(dcTree, acTree, compressedBits, prevDC[compIdx]);
                        Grid<double> dequantized = dequantize(coeffs, quantTable);
                        Grid<double> spatial = inverseDCT(dequantized);
                        componentBlocks[compIdx].add(spatial);
                    }
                }
            }
        }
    }

    cout << "Block decoding complete!" << endl;
    cout << "Y blocks: " << componentBlocks[0].size() << endl;
    cout << "Cb blocks: " << componentBlocks[1].size() << endl;
    cout << "Cr blocks: " << componentBlocks[2].size() << endl;
    cout << "Expected Y blocks: " << mcuRows * mcuCols * (jpegInfo.components[0].hSample * jpegInfo.components[0].vSample) << endl;
    cout << "Expected Cb/Cr blocks: " << mcuRows * mcuCols * (jpegInfo.components[1].hSample * jpegInfo.components[1].vSample) << endl;

    // ==================== RECONSTRUCT IMAGE ====================

    img.setSize(jpegInfo.width, jpegInfo.height);

    //PRINT
    cout << "Canvas size set to " << jpegInfo.width << "x" << jpegInfo.height << endl;
    cout << "Starting reconstruction, numComponents = " << jpegInfo.numComponents << endl;  // ADD THIS

    // Handle grayscale vs color
    if (jpegInfo.numComponents == 1) {

        // Grayscale image
        cout << "Entering grayscale branch" << endl;  // ADD THIS

        Vector<Grid<double>>& yBlocks = componentBlocks[0];
        int blockIdx = 0;

        int blocksPerRow = (jpegInfo.width + 7) / 8;

        for (int y = 0; y < jpegInfo.height; y++) {
            for (int x = 0; x < jpegInfo.width; x++) {
                int blockRow = y / 8;
                int blockCol = x / 8;
                int pixelY = y % 8;
                int pixelX = x % 8;

                int blockIndex = blockRow * blocksPerRow + blockCol;

                if (blockIndex < yBlocks.size()) {
                    double yVal = yBlocks[blockIndex][pixelY][pixelX] + 128;
                    int gray = clamp(yVal);

                    int rgb = (gray << 16) | (gray << 8) | gray;
                    img.setRGB(x, y, rgb);
                } else {
                    img.setRGB(x, y, 0);  // Black for missing data
                }
            }
        }

    } else if (jpegInfo.numComponents == 3) {
        cout << "Entering color branch" << endl;

        // Color image (YCbCr)
        Vector<Grid<double>>& yBlocks = componentBlocks[0];
        Vector<Grid<double>>& cbBlocks = componentBlocks[1];
        Vector<Grid<double>>& crBlocks = componentBlocks[2];

        JPEGComponent& yComp = jpegInfo.components[0];
        JPEGComponent& cbComp = jpegInfo.components[1];
        JPEGComponent& crComp = jpegInfo.components[2];

        bool isSubsampled = (cbComp.hSample < yComp.hSample || cbComp.vSample < yComp.vSample);
        cout << "Subsampled: " << isSubsampled << endl;

        cout << "Starting pixel loop for " << jpegInfo.height << " x " << jpegInfo.width << " pixels..." << endl;

        Grid<int> pixels(jpegInfo.height, jpegInfo.width);

        for (int y = 0; y < jpegInfo.height; y++) {
            if (y % 100 == 0) {
                cout << "Processing row " << y << " of " << jpegInfo.height << endl;
            }

            for (int x = 0; x < jpegInfo.width; x++) {
                // Y component
                int yMcuX = x / (8 * yComp.hSample);
                int yMcuY = y / (8 * yComp.vSample);
                int yBlockInMcuX = (x % (8 * yComp.hSample)) / 8;
                int yBlockInMcuY = (y % (8 * yComp.vSample)) / 8;
                int yBlockIndex = (yMcuY * mcusPerRow + yMcuX) * (yComp.hSample * yComp.vSample)
                                  + yBlockInMcuY * yComp.hSample + yBlockInMcuX;

                double yVal = 0;
                if (yBlockIndex < yBlocks.size()) {
                    yVal = yBlocks[yBlockIndex][y % 8][x % 8];
                }

                // Cb, Cr components
                int cbX = x / (yComp.hSample / cbComp.hSample);
                int cbY = y / (yComp.vSample / cbComp.vSample);
                int cbMcuX = cbX / (8 * cbComp.hSample);
                int cbMcuY = cbY / (8 * cbComp.vSample);
                int cbBlockInMcuX = (cbX % (8 * cbComp.hSample)) / 8;
                int cbBlockInMcuY = (cbY % (8 * cbComp.vSample)) / 8;
                int cbBlockIndex = (cbMcuY * mcusPerRow + cbMcuX) * (cbComp.hSample * cbComp.vSample)
                                   + cbBlockInMcuY * cbComp.hSample + cbBlockInMcuX;

                double cbVal = 0, crVal = 0;
                if (cbBlockIndex < cbBlocks.size()) {
                    cbVal = cbBlocks[cbBlockIndex][cbY % 8][cbX % 8];
                    crVal = crBlocks[cbBlockIndex][cbY % 8][cbX % 8];
                }

                // Convert YCbCr to RGB
                int r, g, b;
                ycbcrToRGB(yVal, cbVal, crVal, r, g, b);

                int rgb = (r << 16) | (g << 8) | b;
                pixels[y][x] = rgb;
            }
        }

        cout << "Pixel loop complete! Converting to canvas..." << endl;
        img.fromGrid(pixels);
        cout << "Image conversion complete!" << endl;
    }

    //PRINT
    cout << "Image reconstruction complete!" << endl;  // ADD HERE (after the if/else block)


    // ==================== CLEANUP ====================


    for (int tableId : jpegInfo.huffmanDCTrees) {
        deallocateTree(jpegInfo.huffmanDCTrees[tableId]);
    }
    for (int tableId : jpegInfo.huffmanACTrees) {
        deallocateTree(jpegInfo.huffmanACTrees[tableId]);
    }
}
