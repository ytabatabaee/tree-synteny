"""Original-block references for the pieces of a downward refinement."""

from itertools import pairwise, repeat


class RefinedLineage:
    """Store piece ranges by original block and derive provenance on export."""

    __slots__ = ("ambiguous", "offsets", "originals", "pieces")

    def __init__(self, originals, pieces, offsets, ambiguous):
        self.originals = originals
        self.pieces = pieces
        self.offsets = offsets
        self.ambiguous = ambiguous

    def ranges(self):
        """Yield the original block and its half-open range of piece indices."""
        for original, (start, end) in zip(self.originals, pairwise(self.offsets), strict=True):
            yield original, start, end

    def original_ids(self):
        for original, start, end in self.ranges():
            yield from repeat(original.block_id, end - start)

    def __iter__(self):
        for original, start, end in self.ranges():
            for index in range(start, end):
                yield {
                    "block_id": self.pieces[index].block_id,
                    "original_block_id": original.block_id,
                    "original_start": original.start,
                    "original_end": original.end,
                    "original_mapping_status": original.mapping_status,
                    "original_classification": original.classification,
                    "ambiguous_breakpoint": self.ambiguous is not None and bool(self.ambiguous[index]),
                }


def original_block_ids(lineage):
    """Read original IDs from a compact lineage or a saved JSON lineage."""
    if isinstance(lineage, RefinedLineage):
        return lineage.original_ids()
    return (record["original_block_id"] for record in lineage)
