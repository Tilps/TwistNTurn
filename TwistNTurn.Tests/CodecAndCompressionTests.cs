using System;
using Microsoft.VisualStudio.TestTools.UnitTesting;
using TwistNTurn;
using TwistNTurn.Web.Services;

namespace TwistNTurn.Tests
{
    [TestClass]
    public class CodecAndCompressionTests
    {
        [TestMethod]
        [DataRow(MeshType.Square, 5, 5)]
        [DataRow(MeshType.SquareSymmetrical, 6, 6)]
        [DataRow(MeshType.Hexagonal2, 5, 5)]
        [DataRow(MeshType.Hexagonal3, 3, 3)]
        [DataRow(MeshType.Hexagonal4, 3, 3)]
        public void PuzzleCodec_RoundTrip_PreservesCluesAndTopology(MeshType type, int width, int height)
        {
            var original = new Mesh(width, height, type);

            // Set a few arbitrary clues
            if (original.Intersections.Count > 4)
            {
                original.Intersections[1].Type = IntersType.Twist; // white pearl
                original.Intersections[3].Type = IntersType.Turn;  // black pearl
            }

            string encoded = PuzzleCodec.Encode(original, width, height);
            Assert.IsFalse(string.IsNullOrWhiteSpace(encoded));

            var decoded = PuzzleCodec.Decode(encoded);
            Assert.IsNotNull(decoded);
            Assert.AreEqual(original.MeshType, decoded.MeshType);
            Assert.AreEqual(original.Intersections.Count, decoded.Intersections.Count);

            for (int i = 0; i < original.Intersections.Count; i++)
            {
                Assert.AreEqual(original.Intersections[i].Type, decoded.Intersections[i].Type,
                    $"Clue mismatch at intersection {i}");
            }
        }

        [TestMethod]
        public void PuzzleCodec_LegacyFormat_DecodesCorrectly()
        {
            // Legacy format: "{width}x{height}:{cluestring}"
            // Clue string contains '.' for unknown, '1' for twist (white), '2' for turn (black)
            string legacy = "3x3:.1.2.....";
            var mesh = PuzzleCodec.Decode(legacy);

            Assert.IsNotNull(mesh);
            Assert.AreEqual(MeshType.Square, mesh.MeshType);
            Assert.AreEqual(IntersType.Twist, mesh.Intersections[1].Type);
            Assert.AreEqual(IntersType.Turn, mesh.Intersections[3].Type);
            Assert.AreEqual(IntersType.Unknown, mesh.Intersections[0].Type);
        }

        [TestMethod]
        [DataRow("a")]
        [DataRow("ab")]
        [DataRow("abc")]
        [DataRow("abcd")]
        [DataRow("sq/10x10/5w3b12w8b...sample_puzzle_string_with_data")]
        public void PuzzleCompression_RoundTrip_CompressesAndDecompresses(string original)
        {
            string compressed = PuzzleCompression.Compress(original);

            Assert.IsFalse(string.IsNullOrWhiteSpace(compressed));
            Assert.DoesNotContain('+', compressed);
            Assert.DoesNotContain('/', compressed);
            Assert.DoesNotContain('=', compressed);
            string decompressed = PuzzleCompression.Decompress(compressed);

            Assert.AreEqual(original, decompressed);
        }

        [TestMethod]
        public void EdgeStateSerialization_RoundTrip_PreservesAllStates()
        {
            var mesh = new Mesh(4, 4, MeshType.Square);

            mesh.Edges[0].State = EdgeState.Filled;
            mesh.Edges[1].State = EdgeState.Excluded;
            mesh.Edges[2].State = EdgeState.Empty;
            mesh.Edges[3].State = EdgeState.Filled;

            string stateString = mesh.ToEdgeStateString();
            Assert.IsFalse(string.IsNullOrWhiteSpace(stateString));

            var mesh2 = new Mesh(4, 4, MeshType.Square);
            mesh2.FromEdgeStateString(stateString);

            for (int i = 0; i < mesh.Edges.Count; i++)
            {
                Assert.AreEqual(mesh.Edges[i].State, mesh2.Edges[i].State,
                    $"Edge state mismatch at edge {i}");
            }
        }

        [TestMethod]
        [DataRow("Hexagon 2", MeshType.Hexagonal2)]
        [DataRow("Hexagon2", MeshType.Hexagonal2)]
        [DataRow("Hexagonal2", MeshType.Hexagonal2)]
        [DataRow("hex2", MeshType.Hexagonal2)]
        [DataRow("Hexagon 3", MeshType.Hexagonal3)]
        [DataRow("Hexagon3", MeshType.Hexagonal3)]
        [DataRow("Hexagonal3", MeshType.Hexagonal3)]
        [DataRow("hex3", MeshType.Hexagonal3)]
        [DataRow("Hexagon 4", MeshType.Hexagonal4)]
        [DataRow("Hexagon4", MeshType.Hexagonal4)]
        [DataRow("Hexagonal4", MeshType.Hexagonal4)]
        [DataRow("hex4", MeshType.Hexagonal4)]
        [DataRow("Square", MeshType.Square)]
        [DataRow("sq", MeshType.Square)]
        [DataRow("Square Symmetrical", MeshType.SquareSymmetrical)]
        [DataRow("SquareSymmetrical", MeshType.SquareSymmetrical)]
        [DataRow("sqs", MeshType.SquareSymmetrical)]
        public void PuzzleHelper_MeshTypeFromString_ParsesCorrectly(string input, MeshType expected)
        {
            var result = PuzzleHelper.MeshTypeFromString(input);
            Assert.AreEqual(expected, result);
        }

        [TestMethod]
        [DataRow(MeshType.Hexagonal2, 5, 5)]
        [DataRow(MeshType.Hexagonal3, 3, 3)]
        [DataRow(MeshType.Hexagonal4, 3, 3)]
        public void PuzzleHelper_HexagonalTopologies_DefaultSizeAndParse(MeshType type, int expectedW, int expectedH)
        {
            PuzzleHelper.GetDefaultSize(type, out int w, out int h);
            Assert.AreEqual(expectedW, w);
            Assert.AreEqual(expectedH, h);

            bool ok = PuzzleHelper.ParseSize($"{expectedW}x{expectedH}", type, out int pw, out int ph);
            Assert.IsTrue(ok);
            Assert.AreEqual(expectedW, pw);
            Assert.AreEqual(expectedH, ph);
        }

        [TestMethod]
        public void GameService_TryExtractPuzzleHashPayload_HandlesRawAndPercentEncodedHashes()
        {
            Assert.IsFalse(GameService.TryExtractPuzzleHashPayload(null, out _, out _));
            Assert.IsFalse(GameService.TryExtractPuzzleHashPayload("", out _, out _));
            Assert.IsFalse(GameService.TryExtractPuzzleHashPayload("#", out _, out _));
            Assert.IsFalse(GameService.TryExtractPuzzleHashPayload("#p=", out _, out _));

            Assert.IsTrue(GameService.TryExtractPuzzleHashPayload("#p=sq/3x3/a0b1", out string norm1, out string payload1));
            Assert.AreEqual("p=sq/3x3/a0b1", norm1);
            Assert.AreEqual("sq/3x3/a0b1", payload1);

            Assert.IsTrue(GameService.TryExtractPuzzleHashPayload("#PUZZLE=sq%2F3x3%2Fa0b1", out _, out string payload2));
            Assert.AreEqual("sq/3x3/a0b1", payload2);

            using var game = new GameService();
            Assert.IsTrue(game.LoadPuzzleText(payload2));
            Assert.IsNotNull(game.CurrentMesh);
            Assert.AreEqual(16, game.CurrentMesh.Intersections.Count);
            Assert.AreEqual(IntersType.Twist, game.CurrentMesh.Intersections[1].Type);
            Assert.AreEqual(IntersType.Turn, game.CurrentMesh.Intersections[4].Type);
        }

        [TestMethod]
        public void GameService_TryExtractPuzzleQueryPayload_HandlesLegacyTwistUrls()
        {
            Assert.IsFalse(GameService.TryExtractPuzzleQueryPayload(null, out _, out _));
            Assert.IsFalse(GameService.TryExtractPuzzleQueryPayload("", out _, out _));
            Assert.IsFalse(GameService.TryExtractPuzzleQueryPayload("?", out _, out _));
            Assert.IsFalse(GameService.TryExtractPuzzleQueryPayload("?foo=bar", out _, out _));
            Assert.IsFalse(GameService.TryExtractPuzzleQueryPayload("?puzzle=", out _, out _));

            const string legacy15 = "15x15:g0h00a00c00a00b00a00c00a00h0h00a00c00a00b00a00c00a00h1g0b0b1c00b0g0h00a00c00a00b00a00c00a00h0c0d00a00a0a00a00b00a00c00a00h0";
            const string legacy10 = "10x10:a10b0c1m000a0a11b0b0c0c0a0g1b00d0f0b1b0a0e0e1e101";
            const string legacy8 = "8x8:c0b0c0b10a0c0c01b01g10i0a0h100";

            Assert.IsTrue(GameService.TryExtractPuzzleQueryPayload($"?puzzle={legacy15}", out string k15, out string p15));
            Assert.AreEqual($"puzzle={legacy15}", k15);
            Assert.AreEqual(legacy15, p15);

            Assert.IsTrue(GameService.TryExtractPuzzleQueryPayload($"?utm=1&PUZZLE=10x10%3A{legacy10[6..]}", out _, out string p10));
            Assert.AreEqual(legacy10, p10);

            Assert.IsTrue(GameService.TryExtractPuzzleQueryPayload($"?p={legacy8}", out string k8, out string p8));
            Assert.AreEqual($"p={legacy8}", k8);
            Assert.AreEqual(legacy8, p8);

            using var game = new GameService();
            Assert.IsTrue(game.LoadPuzzleText(p10));
            Assert.IsNotNull(game.CurrentMesh);
            Assert.AreEqual(9, game.ActiveWidth);
            Assert.AreEqual(9, game.ActiveHeight);
            Assert.AreEqual(100, game.CurrentMesh.Intersections.Count);

            Assert.IsTrue(game.LoadPuzzleText(p8));
            Assert.AreEqual(7, game.ActiveWidth);
            Assert.AreEqual(7, game.ActiveHeight);
            Assert.AreEqual(64, game.CurrentMesh.Intersections.Count);
            Assert.AreEqual(SolveState.Solved, PuzzleHelper.CreateFullSolverMesh(game.CurrentMesh).TrySolve());
        }
    }
}

