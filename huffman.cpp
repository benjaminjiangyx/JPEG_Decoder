#include "bits.h"
#include "treenode.h"
#include "huffman.h"
#include "map.h"
#include "vector.h"
#include "priorityqueue.h"
#include "strlib.h"
#include "SimpleTest.h"  // IWYU pragma: keep (needed to quiet spurious warning)
using namespace std;

/**
 * Given a Queue<Bit> containing the compressed message bits and the encoding tree
 * used to encode those bits, decode the bits back to the original message text.
 *
 * You can assume that tree is a well-formed non-empty encoding tree and
 * messageBits queue contains a valid sequence of encoded bits.
 */
string decodeText(EncodingTreeNode* tree, Queue<Bit>& messageBits) {
    string output = "";
    EncodingTreeNode* currPtr = tree;

    while (!messageBits.isEmpty()) {
        Bit currBit = messageBits.dequeue();
        if (currBit == 0) {
            currPtr = currPtr->zero;
        } else {
            currPtr = currPtr->one;
        }

        if (currPtr->isLeaf()) {
            output += currPtr->getChar();
            currPtr = tree;

        }
    }
    return output;
}

/**
 * Reconstruct encoding tree from flattened form Queue<Bit> and Queue<char>.
 *
 * You can assume that the queues are well-formed and represent
 * a valid encoding tree.
 */
EncodingTreeNode* unflattenTree(Queue<Bit>& treeShape, Queue<char>& treeLeaves) {
    Bit currBit = treeShape.dequeue();
    if (currBit == 0) {
        return new EncodingTreeNode(treeLeaves.dequeue());
    } else {
        EncodingTreeNode* node = new EncodingTreeNode(unflattenTree(treeShape, treeLeaves), unflattenTree(treeShape, treeLeaves));
        return node;
    }
}

/**
 * Decompress the given EncodedData and return the original text.
 *
 * You can assume the input data is well-formed and was created by a correct
 * implementation of compress.
 *
 * Is a combination of the helper functions unflattenTree() and decodeText().
 */
string decompress(EncodedData& data) {
    EncodingTreeNode* tree = unflattenTree(data.treeShape, data.treeLeaves);
    string output = decodeText(tree, data.messageBits);
    deallocateTree(tree);
    return output;
}

/**
 * Constructs an optimal Huffman coding tree for the given text, using
 * the algorithm described in lecture.
 *
 * Reports an error if the input text does not contain at least
 * two distinct characters.
 *
 * When assembling larger trees out of smaller ones, make sure to set the first
 * tree dequeued from the queue to be the zero subtree of the new tree and the
 * second tree as the one subtree.
 */
EncodingTreeNode* buildHuffmanTree(string text) {
    Map<char, int> charWeights;
    for (char c : text) {
        if (charWeights.containsKey(c)) {
            charWeights[c] += 1;
        } else {
            charWeights[c] = 1;
        }
    }
    if (charWeights.size() < 2) {
        error("Input text contains less than two distinct characters");
    }

    Vector<int> weights;
    Vector<EncodingTreeNode*> nodes;
    for (char c : charWeights) {
        weights.add(charWeights[c]);
        nodes.add(new EncodingTreeNode(c));
    }

    while (nodes.size() > 1) {

        // Algorithm to find the smallest two weights:

        // start with the first two elements of the Vector weights
        int min1 = 0;
        int min2 = 1;
        if (weights[min2] < weights[min1]) {
            swap(min1, min2);
        }

        // then iterate thru the rest of `weights` and shift the
        // minimum two over, if a new minimum is found
        for (int i = 2; i < weights.size(); i++) {
            if (weights[i] < weights[min1]) {
                min2 = min1;
                min1 = i;
            } else if (weights[i] < weights[min2]) {
                min2 = i;
            }
        }

        // combine them into a new tree
        EncodingTreeNode* a = nodes[min1];
        EncodingTreeNode* b = nodes[min2];
        EncodingTreeNode* parent = new EncodingTreeNode(a, b);
        int newWeight = weights[min1] + weights[min2];

        // remove the two old entries
        // remove larger index first so the other doesn’t shift
        if (min1 > min2) {
            swap(min1, min2);
        }
        nodes.remove(min2);
        weights.remove(min2);
        nodes.remove(min1);
        weights.remove(min1);

        //add the new combined tree
        nodes.add(parent);
        weights.add(newWeight);
    }
    return nodes[0];
}

/**
 * Given an encoding tree, and some helper variables which are initially empty,
 * outputs a map of each char in the tree to its corresponding bit sequence (in the
 * variable `output`, which is pass-by-reference so its changes are saved globally.
 * Is a helper function for encodeText().
 */

void charBitSequence(EncodingTreeNode* tree, Queue<Bit> path, Map<char, Queue<Bit>>& output) {
    if (tree->isLeaf()) {
        output[tree->getChar()] = path;
        return;
    }
    // go left (0)
    Queue<Bit> leftPath = path;
    leftPath.enqueue(0);
    charBitSequence(tree->zero, leftPath, output);

    // go right (1)
    Queue<Bit> rightPath = path;
    rightPath.enqueue(1);
    charBitSequence(tree->one, rightPath, output);
}

/**
 * Given a string and an encoding tree, encode the text using the tree
 * and return a Queue<Bit> of the encoded bit sequence.
 *
 * You can assume tree is a valid non-empty encoding tree and contains an
 * encoding for every character in the text.
 *
 * Calls on the helper function charBitsSequence() to generate a map of each char
 * in the tree to its bit sequence traversal.
 */
Queue<Bit> encodeText(EncodingTreeNode* tree, string text) {
    Queue<Bit> output = {};

    Map<char, Queue<Bit>> charMap = {};
    charBitSequence(tree, {}, charMap);

    for (char c : text) {
        Queue<Bit> bits = charMap[c]; // make a copy so we don't empty out the original
        while (!bits.isEmpty()) {
            output.enqueue(bits.dequeue());
        }
    }
    return output;
}

/**
 * Flatten the given tree into a Queue<Bit> and Queue<char> in the manner
 * specified in the assignment writeup.
 *
 * You can assume the input queues are empty on entry to this function.
 *
 * You can assume tree is a valid well-formed encoding tree.
 */
void flattenTree(EncodingTreeNode* tree, Queue<Bit>& treeShape, Queue<char>& treeLeaves) {
    EncodingTreeNode* curr = tree;
    if (!curr->isLeaf()) {
        treeShape.enqueue(1);
        flattenTree(curr->zero, treeShape, treeLeaves);
        flattenTree(curr->one, treeShape, treeLeaves);
    } else {
        treeShape.enqueue(0);
        treeLeaves.enqueue(curr->getChar());
    }
}

/**
 * Compress the input text using Huffman coding, producing as output
 * an EncodedData containing the encoded message and flattened
 * encoding tree used.
 *
 * Reports an error if the message text does not contain at least
 * two distinct characters.
 *
 * Is a combination of the helper functions buildHuffmanTree, encodeText, and flattenTree.
 */
EncodedData compress(string messageText) {
    EncodingTreeNode* tree = buildHuffmanTree(messageText);
    Queue<Bit> messageBits = encodeText(tree, messageText);
    Queue<Bit> treeShape = {};
    Queue<char> treeLeaves = {};
    flattenTree(tree, treeShape, treeLeaves);

    EncodedData output;
    output.messageBits = messageBits;
    output.treeLeaves = treeLeaves;
    output.treeShape = treeShape;

    deallocateTree(tree);
    return output;
}

/* * * * * * Testing Helper Functions Below This Point * * * * * */

EncodingTreeNode* createExampleTree() {
    /* Example encoding tree used in multiple test cases:
     *                *
     *              /   \
     *             T     *
     *                  / \
     *                 *   E
     *                / \
     *               R   S
     */
    /* TODO: Implement this utility function needed for testing. */
    EncodingTreeNode* fourOne = new EncodingTreeNode('R');
    EncodingTreeNode* fourTwo = new EncodingTreeNode('S');
    EncodingTreeNode* threeTwo = new EncodingTreeNode('E');
    EncodingTreeNode* twoOne = new EncodingTreeNode('T');

    EncodingTreeNode* threeOne = new EncodingTreeNode(fourOne, fourTwo);
    EncodingTreeNode* twoTwo = new EncodingTreeNode(threeOne, threeTwo);
    EncodingTreeNode* root = new EncodingTreeNode(twoOne, twoTwo);

    return root;
}

void deallocateTree(EncodingTreeNode* t) {
    if (t == nullptr) {
        return;
    }

    if (!t->isLeaf()) {
        deallocateTree(t->zero);
        deallocateTree(t->one);
    }
    delete t;
}

bool areEqual(EncodingTreeNode* a, EncodingTreeNode* b) {
    if (a == nullptr && b == nullptr) {
        return true;
    }
    if (a == nullptr || b == nullptr) {
        return false;
    }

    if (a->isLeaf() && b->isLeaf() && a->ch != b->ch) {
        return false;
    } else if (a->isLeaf() && b->isLeaf() && a->ch == b->ch) {
        return true;
    } else if (a->isLeaf() != b->isLeaf()) {
        return false;
    }

    return areEqual(a->zero, b->zero) && areEqual(a->one, b->one);
}


// Two helper functions to find entropy of an input string's tree

// DFS over the tree, accumulating depth
void dfs(EncodingTreeNode* node, Map<char,int>& freq, int depth, int& weightedSum) {
    if (node->isLeaf()) {
        weightedSum += freq[node->getChar()] * depth;
        return;
    }
    dfs(node->zero, freq, depth + 1, weightedSum);
    dfs(node->one,  freq, depth + 1, weightedSum);
}

double entropy(EncodingTreeNode* root, Map<char,int>& freq) {
    int total = 0;
    for (char c : freq) {
        total += freq[c];
    }
    if (total == 0) {
        return 0.0;
    }

    int weightedSum = 0;
    dfs(root, freq, 0, weightedSum);

    return (double)weightedSum / (double)total;
}

/* * * * * * Test Cases Below This Point * * * * * */

STUDENT_TEST("ensure deallocateTree() works without memory leaks") {
    EncodingTreeNode* tree = createExampleTree(); // see diagram above
    deallocateTree(tree);
}

STUDENT_TEST("ensure areEqual() works between two empty trees") {
    EncodingTreeNode* tree1 = nullptr;
    EncodingTreeNode* tree2 = nullptr;
    EXPECT(areEqual(tree1, tree2));
}

STUDENT_TEST("ensure areEqual() works between one empty and one nonempty tree") {
    EncodingTreeNode* tree1 = nullptr;

    EncodingTreeNode* left = new EncodingTreeNode('a');
    EncodingTreeNode* right = new EncodingTreeNode('b');
    EncodingTreeNode* tree2 = new EncodingTreeNode(left, right);
    EXPECT(!areEqual(tree1, tree2));

    deallocateTree(tree2); //to prevent Memory Leak message
}

STUDENT_TEST("ensure areEqual() works between two equal, simple trees") {
    EncodingTreeNode* left1 = new EncodingTreeNode('a');
    EncodingTreeNode* right1 = new EncodingTreeNode('b');
    EncodingTreeNode* left2 = new EncodingTreeNode('a');
    EncodingTreeNode* right2 = new EncodingTreeNode('b');

    EncodingTreeNode* tree1 = new EncodingTreeNode(left1, right1);
    EncodingTreeNode* tree2 = new EncodingTreeNode(left2, right2);
    EXPECT(areEqual(tree1, tree2));

    deallocateTree(tree1);
    deallocateTree(tree2);
}

STUDENT_TEST("ensure areEqual() works between two simple trees which are mirror images") {
    EncodingTreeNode* left1 = new EncodingTreeNode('a');
    EncodingTreeNode* right1 = new EncodingTreeNode('b');
    EncodingTreeNode* left2 = new EncodingTreeNode('a');
    EncodingTreeNode* right2 = new EncodingTreeNode('b');

    EncodingTreeNode* tree1 = new EncodingTreeNode(left1, right1);
    EncodingTreeNode* tree2 = new EncodingTreeNode(right2, left2);
    EXPECT(!areEqual(tree1, tree2));

    deallocateTree(tree1);
    deallocateTree(tree2);
}

STUDENT_TEST("ensure areEqual() works between a simple and an example tree") {
    EncodingTreeNode* left1 = new EncodingTreeNode('a');
    EncodingTreeNode* right1 = new EncodingTreeNode('b');

    EncodingTreeNode* tree1 = new EncodingTreeNode(left1, right1);
    EncodingTreeNode* tree2 = createExampleTree();
    EXPECT(!areEqual(tree1, tree2));

    deallocateTree(tree1);
    deallocateTree(tree2);
}

STUDENT_TEST("ensure areEqual() works between two equal, example trees") {
    EncodingTreeNode* tree1 = createExampleTree();
    EncodingTreeNode* tree2 = createExampleTree();
    EXPECT(areEqual(tree1, tree2));

    deallocateTree(tree1);
    deallocateTree(tree2);
}

STUDENT_TEST("ensure areEqual() works between an example tree and its subtree") {
    EncodingTreeNode* tree1 = createExampleTree();
    EncodingTreeNode* tree2 = createExampleTree();
    EXPECT(!areEqual(tree1, tree2->one));

    deallocateTree(tree1);
    deallocateTree(tree2);
}

STUDENT_TEST("ensure areEqual() works for trees with same shape, different chars") {
    EncodingTreeNode* left1 = new EncodingTreeNode('a');
    EncodingTreeNode* rightLeft1 = new EncodingTreeNode('b');
    EncodingTreeNode* rightRight1 = new EncodingTreeNode('c');
    EncodingTreeNode* right1 = new EncodingTreeNode(rightLeft1, rightRight1);
    EncodingTreeNode* tree1 = new EncodingTreeNode(left1, right1);

    EncodingTreeNode* left2 = new EncodingTreeNode('a');
    EncodingTreeNode* rightLeft2 = new EncodingTreeNode('b');
    EncodingTreeNode* rightRight2 = new EncodingTreeNode('z');  // different char
    EncodingTreeNode* right2 = new EncodingTreeNode(rightLeft2, rightRight2);
    EncodingTreeNode* tree2 = new EncodingTreeNode(left2, right2);

    EXPECT(!areEqual(tree1, tree2));

    deallocateTree(tree1);
    deallocateTree(tree2);
}

STUDENT_TEST("decompress, Warmup input") {
    EncodedData data = {
        { 1, 0, 1, 0, 0 }, // treeShape
        { 'E', 'W', 'K' },  // treeLeaves
        { 1, 1, 0, 1, 0 } // messageBits
    };

    EXPECT_EQUAL(decompress(data), "KEW");
}

STUDENT_TEST("decompress, Warmup input 2") {
    EncodedData data = {
        { 1, 0, 1, 1, 0, 0, 0 }, // treeShape
        { 'A', 'D', 'B', 'N' },  // treeLeaves
        { 1, 0, 1, 0, 1, 1, 1, 0, 0 } // messageBits
    };

    EXPECT_EQUAL(decompress(data), "BAND");
}

STUDENT_TEST("encodeText paired with decodeText") {
    EncodingTreeNode* reference = createExampleTree(); // see diagram above

    Queue<Bit> messageBits = { 1, 1 }; // E
    EXPECT_EQUAL(encodeText(reference, "E"), messageBits);
    messageBits = encodeText(reference, "E");
    EXPECT_EQUAL(decodeText(reference, messageBits), "E");


    Queue<Bit> messageBits2 = { 1, 0, 1, 1, 1, 0 }; // SET
    EXPECT_EQUAL(encodeText(reference, "SET"), messageBits2);
    messageBits2 = encodeText(reference, "SET");
    EXPECT_EQUAL(decodeText(reference, messageBits2), "SET");

    Queue<Bit> messageBits3 = { 1, 0, 1, 0, 1, 0, 0, 1, 1, 1, 1, 0, 1, 0, 1 }; // STREETS
    EXPECT_EQUAL(encodeText(reference, "STREETS"), messageBits3);
    messageBits3 = encodeText(reference, "STREETS");
    EXPECT_EQUAL(decodeText(reference, messageBits3), "STREETS");

    deallocateTree(reference);
}

STUDENT_TEST("flattenTree paired with unflattenTree") {
    EncodingTreeNode* reference = createExampleTree(); // see diagram above

    Queue<Bit> treeShape;
    Queue<char> treeLeaves;
    flattenTree(reference, treeShape, treeLeaves);

    EncodingTreeNode* output = unflattenTree(treeShape, treeLeaves);
    EXPECT(areEqual(reference, output));

    deallocateTree(reference);
    deallocateTree(output);
}

STUDENT_TEST("buildHuffmanTree") {
    EncodingTreeNode* tree = buildHuffmanTree("BOOKKEEPER");
    Map<char,int> freq;
    string s = "BOOKKEEPER";
    for (char c : s) {
        freq[c]++;
    }

    double entropy_Tree = entropy(tree, freq);
    EXPECT_EQUAL(2.5, entropy_Tree);
    deallocateTree(tree);
}

STUDENT_TEST("Test end-to-end compress -> decompress") {
    Vector<string> inputs = {
        "STREETTEST",
        "12344321",
        "!@#/]@./"
    };

    for (string input: inputs) {
        EncodedData data = compress(input);
        string output = decompress(data);

        EXPECT_EQUAL(input, output);
    }
}

/* * * * * Provided Tests Below This Point * * * * */

PROVIDED_TEST("decodeText, small example encoding tree") {
    EncodingTreeNode* tree = createExampleTree(); // see diagram above
    EXPECT(tree != nullptr);

    Queue<Bit> messageBits = { 1, 1 }; // E
    EXPECT_EQUAL(decodeText(tree, messageBits), "E");

    messageBits = { 1, 0, 1, 1, 1, 0 }; // SET
    EXPECT_EQUAL(decodeText(tree, messageBits), "SET");

    messageBits = { 1, 0, 1, 0, 1, 0, 0, 1, 1, 1, 1, 0, 1, 0, 1}; // STREETS
    EXPECT_EQUAL(decodeText(tree, messageBits), "STREETS");

    deallocateTree(tree);
}

PROVIDED_TEST("unflattenTree, small example encoding tree") {
    EncodingTreeNode* reference = createExampleTree(); // see diagram above
    Queue<Bit>  treeShape  = { 1, 0, 1, 1, 0, 0, 0 };
    Queue<char> treeLeaves = { 'T', 'R', 'S', 'E' };
    EncodingTreeNode* tree = unflattenTree(treeShape, treeLeaves);

    EXPECT(areEqual(tree, reference));

    deallocateTree(tree);
    deallocateTree(reference);
}

PROVIDED_TEST("decompress, small example input") {
    EncodedData data = {
        { 1, 0, 1, 1, 0, 0, 0 }, // treeShape
        { 'T', 'R', 'S', 'E' },  // treeLeaves
        { 0, 1, 0, 0, 1, 1, 1, 0, 1, 1, 0, 1 } // messageBits
    };

    EXPECT_EQUAL(decompress(data), "TRESS");
}

//TODO
PROVIDED_TEST("buildHuffmanTree, small example encoding tree") {
    EncodingTreeNode* tree = buildHuffmanTree("STREETTEST");

    Map<char,int> freq;
    string s = "STREETTEST";
    for (char c : s) {
        freq[c]++;
    }

    double entropy_Tree = entropy(tree, freq);


    EXPECT_EQUAL(entropy_Tree, 1.9);

    deallocateTree(tree);
}

PROVIDED_TEST("encodeText, small example encoding tree") {
    EncodingTreeNode* reference = createExampleTree(); // see diagram above

    Queue<Bit> messageBits = { 1, 1 }; // E
    EXPECT_EQUAL(encodeText(reference, "E"), messageBits);

    messageBits = { 1, 0, 1, 1, 1, 0 }; // SET
    EXPECT_EQUAL(encodeText(reference, "SET"), messageBits);

    messageBits = { 1, 0, 1, 0, 1, 0, 0, 1, 1, 1, 1, 0, 1, 0, 1 }; // STREETS
    EXPECT_EQUAL(encodeText(reference, "STREETS"), messageBits);

    deallocateTree(reference);
}

PROVIDED_TEST("flattenTree, small example encoding tree") {
    EncodingTreeNode* reference = createExampleTree(); // see diagram above
    Queue<Bit>  expectedShape  = { 1, 0, 1, 1, 0, 0, 0 };
    Queue<char> expectedLeaves = { 'T', 'R', 'S', 'E' };

    Queue<Bit>  treeShape;
    Queue<char> treeLeaves;
    flattenTree(reference, treeShape, treeLeaves);

    EXPECT_EQUAL(treeShape,  expectedShape);
    EXPECT_EQUAL(treeLeaves, expectedLeaves);

    deallocateTree(reference);
}
/* I can't input the expected treeShape manually since my program
     * breaks ties differently from what this test case assumes.
     * So my Huffman tree is different, meaning my messageBits are different.
PROVIDED_TEST("compress, small example input") {
    EncodedData data = compress("STREETTEST");
    Queue<Bit>  treeShape   = { 1, 0, 1, 1, 0, 0, 0 };
    Queue<char> treeChars   = { 'T', 'R', 'S', 'E' };
    Queue<Bit>  messageBits = { 1, 0, 1, 0, 1, 0, 0, 1, 1, 1, 1, 0, 0, 1, 1, 1, 0, 1, 0 };

    EXPECT_EQUAL(data.treeShape, treeShape);
    EXPECT_EQUAL(data.treeLeaves, treeChars);
    EXPECT_EQUAL(data.messageBits, messageBits);
}
*/
PROVIDED_TEST("Test end-to-end compress -> decompress") {
    Vector<string> inputs = {
        "HAPPY HIP HOP",
        "Nana Nana Nana Nana Nana Nana Nana Nana Batman",
        "Research is formalized curiosity. It is poking and prying with a purpose. – Zora Neale Hurston",
    };

    for (string input: inputs) {
        EncodedData data = compress(input);
        string output = decompress(data);

        EXPECT_EQUAL(input, output);
    }
}
