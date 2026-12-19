"""Tests for Europe PMC JATS fullTextXML slicer & allele conflict quarantine."""

from __future__ import annotations

from vwf_agent.adapters.fulltext_slicer import (
    build_traceable_literature_clues,
    slice_fulltext_xml_for_allele,
)
from vwf_agent.normalize import normalize_allele


def test_fulltext_jats_xml_slicer_separates_target_and_conflicting_alleles() -> None:
    jats_xml = """
    <article>
      <body>
        <sec>
          <title>Results</title>
          <p>Patient 12 carried heterozygous c.3797C&gt;A (p.Pro1266Gln) with Type 1 VWD phenotype.</p>
          <p>In contrast, Patient 15 carried c.3797C&gt;T (p.Pro1266Leu), the New York/Malmo variant.</p>
        </sec>
        <table-wrap>
          <label>Table 2</label>
          <table>
            <tr><th>Patient</th><th>Variant</th><th>VWF:Ag</th></tr>
            <tr><td>P12</td><td>c.3797C&gt;A</td><td>28 IU/dL</td></tr>
            <tr><td>P15</td><td>c.3797C&gt;T</td><td>72 IU/dL</td></tr>
          </table>
        </table-wrap>
      </body>
    </article>
    """
    allele_a = normalize_allele(
        raw_hgvs_c="c.3797C>A", raw_hgvs_p="p.Pro1266Gln", rsid="rs61749370", exon=28
    )
    res = slice_fulltext_xml_for_allele(jats_xml, allele=allele_a, pmid="99999999", pmcid="PMC9999999")
    assert res.fetch_status == "FETCHED_XML"
    assert len(res.allele_matched_hits) == 2
    assert len(res.conflicting_allele_hits) == 2
    assert any(h.section_type == "TABLE_ROW" and "Table 2" in h.locator for h in res.allele_matched_hits)
    assert all("c.3797C>T" in h.verbatim_text for h in res.conflicting_allele_hits)

    clues = build_traceable_literature_clues(allele_a, [res])
    assert len(clues) == 2
    assert all(c.is_database_label_only is True for c in clues)
