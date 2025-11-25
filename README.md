# JPEG Decoder (Baseline DCT)

This project implements a simple JPEG decoder that reads a `.jpg` file, parses its headers, decodes the compressed image data, and reconstructs the final RGB image. It focuses on the **Baseline DCT JPEG format**, which is the most common form of JPEG.

## What This Decoder Handles
- SOI, SOF0, DQT, DHT, SOS, and EOI JPEG markers  
- Quantization tables  
- Huffman tables for DC and AC coefficients  
- Zig-zag ordering  
- Dequantization  
- Inverse DCT on 8×8 blocks  
- YCbCr → RGB conversion  
- Grayscale and color JPEGs  
- Subsampled chroma channels (e.g., 4:2:0)

## How It Works (Quick Overview)
1. **Parse JPEG headers**  
   - Reads image size, components, sampling factors  
   - Loads quantization and Huffman tables  

2. **Extract compressed bitstream**  
   - Handles marker detection and byte-stuffing  
   - Converts entropy-coded data into a queue of bits  

3. **Decode MCU blocks**  
   - Huffman-decode DC and AC values  
   - Reconstruct 8×8 DCT coefficient blocks  
   - Dequantize each block  

4. **Inverse DCT**  
   - Converts frequency data back to spatial pixel values  

5. **Reconstruct final image**  
   - Handles subsampling math  
   - Converts YCbCr to RGB  
   - Writes pixels into a `GCanvas`

## Files Included
- `jpegDecoder.cpp` — main decoder implementation
- `jpegDecoder.h` - main decoder header file
- `bits.cpp`, `bits.h`, `huffman.cpp`, `huffman.h`, `treenode.h` - files containing helper functions and defined structs
- `main.cpp` - boilerplate code

## Usage
Call:
```cpp
loadJpeg(canvas, "image.jpg");
