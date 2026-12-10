from pylipid.plot import plot_residue_data_logo


def test_memprotmd_palette_renders_exact_colours(tmp_path):
    path = tmp_path / "memprotmd.svg"
    residues = list("KHDAFCSPX")
    plot_residue_data_logo(
        list(range(1, len(residues) + 1)), residues, [1] * len(residues),
        color_scheme="memprotmd", fn=str(path), fig_close=True,
    )
    svg = path.read_text()
    for color in ("#2f6fd0", "#5b9ae0", "#c43c4b", "#101a30",
                  "#7a4fc4", "#c09000", "#17946b", "#e07b1a"):
        assert color in svg
